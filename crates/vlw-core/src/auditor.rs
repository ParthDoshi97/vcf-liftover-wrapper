//! Target-side auditing (Phase 4) — the correctness core.
//!
//! Given a normalized record and its liftover result, the auditor decides the
//! final placement on the target assembly and cross-checks it against the target
//! reference, handling every case where a naive lift would be wrong:
//!
//! * **Clean lift** — target REF matches the record's REF; emit unchanged.
//! * **REF/ALT swap** ([`ReasonCode::SwappedAlleles`]) — target REF matches the
//!   record's ALT (works for SNVs *and* indels, via per-candidate window
//!   lengths). Rewrites REF/ALT, reverses AF-like INFO fields, and repairs
//!   genotypes.
//! * **Strand inversion** ([`ReasonCode::ReverseComplementedAlleles`]) — the
//!   chain maps to the opposite strand; alleles are reverse-complemented.
//! * **Chain-gap anchor realignment** ([`ReasonCode::RealignedAnchor`]) — an
//!   indel whose interval straddles a chain gap is re-placed by Needleman-Wunsch
//!   search in a bounded window, rather than dropped.
//! * **STR ambiguity** ([`ReasonCode::StrAmbiguous`]) — in a repeat context where
//!   no allele matches, reject rather than guess.
//! * **Reference mismatch** ([`ReasonCode::MismatchedRefAllele`]) and
//!   **unplaceable** records ([`ReasonCode::NoTarget`],
//!   [`ReasonCode::IndelStraddlesMultipleIntervals`],
//!   [`ReasonCode::CannotLiftOver`]) — rejected with an explicit reason.
//!
//! Every outcome is a [`VariantRecord<Audited>`]; nothing is silently dropped.

use crate::byte_span::Bytes;
use crate::liftover::LiftResult;
use crate::normalizer::ReferenceSequence;
use crate::reason::ReasonCode;
use crate::typestate::{Audited, Mapped, Normalized, Strand, VariantRecord};

/// Tunable auditor behavior.
#[derive(Debug, Clone)]
pub struct AuditConfig {
    /// When `false` (mirrors `--no-swap`), never accept a REF/ALT swap; a locus
    /// that only matches after a swap is rejected as `MismatchedRefAllele`.
    pub swap_enabled: bool,
    /// ± window (bp) for Needleman-Wunsch anchor realignment of chain-gap indels.
    pub realign_window: u64,
    /// INFO keys whose values are allele *fractions*, reversed as `1 - x` on swap.
    pub af_fraction_keys: Vec<Vec<u8>>,
    /// INFO keys whose values are allele *counts*, reversed as `AN - x` on swap.
    pub af_count_keys: Vec<Vec<u8>>,
    /// INFO key giving the allele number (`AN`), used to reverse count keys.
    pub an_key: Vec<u8>,
}

impl Default for AuditConfig {
    fn default() -> Self {
        Self {
            swap_enabled: true,
            realign_window: 50,
            af_fraction_keys: vec![b"AF".to_vec()],
            af_count_keys: vec![b"AC".to_vec()],
            an_key: b"AN".to_vec(),
        }
    }
}

// ---------------------------------------------------------------------------
// Sequence helpers
// ---------------------------------------------------------------------------

/// Complements a single uppercase base (`N` and unknowns map to themselves).
#[must_use]
fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

/// Reverse-complements a sequence.
#[must_use]
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Whether the alleles describe an indel (length-changing) rather than a
/// substitution.
#[must_use]
fn is_indel(ref_allele: &[u8], alt_allele: &[u8]) -> bool {
    ref_allele.len() != alt_allele.len()
}

/// Needleman-Wunsch global alignment score (match +1, mismatch −1, gap −2).
///
/// Used to score candidate anchor placements during realignment. Small alleles
/// only, so the full O(nm) matrix is fine.
#[must_use]
fn nw_score(a: &[u8], b: &[u8]) -> i32 {
    const MATCH: i32 = 1;
    const MISMATCH: i32 = -1;
    const GAP: i32 = -2;
    let (n, m) = (a.len(), b.len());
    let mut prev: Vec<i32> = (0..=m).map(|j| j as i32 * GAP).collect();
    let mut curr = vec![0i32; m + 1];
    for i in 1..=n {
        curr[0] = i as i32 * GAP;
        for j in 1..=m {
            let s = if a[i - 1] == b[j - 1] {
                MATCH
            } else {
                MISMATCH
            };
            curr[j] = (prev[j - 1] + s).max(prev[j] + GAP).max(curr[j - 1] + GAP);
        }
        std::mem::swap(&mut prev, &mut curr);
    }
    prev[m]
}

/// Detects a tandem-repeat period in `window`: the smallest unit length `p`
/// (1..=6) such that `window` is `unit` repeated (at least twice). Returns the
/// period, or `None` if the window is not a short tandem repeat.
#[must_use]
fn repeat_period(window: &[u8]) -> Option<usize> {
    if window.len() < 4 {
        return None;
    }
    (1..=6usize.min(window.len() / 2)).find(|&p| window.chunks(p).all(|c| c == &window[..c.len()]))
}

// ---------------------------------------------------------------------------
// Genotype and INFO repair (applied only on a REF/ALT swap)
// ---------------------------------------------------------------------------

/// Swaps allele indices `0 <-> 1` throughout a genotype-bearing sample column,
/// preserving phasing separators and all non-GT subfields. Missing alleles (`.`)
/// are untouched. The GT is assumed to be the first `:`-delimited subfield (VCF
/// requires this when GT is present).
#[must_use]
pub fn swap_sample_gt(sample: &[u8]) -> Vec<u8> {
    let mut fields = sample.splitn(2, |&b| b == b':');
    let gt = fields.next().unwrap_or(b"");
    let rest = fields.next();

    let mut out = Vec::with_capacity(sample.len());
    let mut num_start: Option<usize> = None;
    let bytes = gt;
    let flush = |out: &mut Vec<u8>, tok: &[u8]| {
        // Swap only the bi-allelic indices 0 and 1; leave others (., 2, 3…) as-is.
        match tok {
            b"0" => out.push(b'1'),
            b"1" => out.push(b'0'),
            other => out.extend_from_slice(other),
        }
    };
    for (i, &b) in bytes.iter().enumerate() {
        if b == b'/' || b == b'|' {
            if let Some(s) = num_start.take() {
                flush(&mut out, &bytes[s..i]);
            }
            out.push(b);
        } else if num_start.is_none() {
            num_start = Some(i);
        }
    }
    if let Some(s) = num_start.take() {
        flush(&mut out, &bytes[s..]);
    }
    if let Some(rest) = rest {
        out.push(b':');
        out.extend_from_slice(rest);
    }
    out
}

/// Swaps genotypes across all tab-separated sample columns.
#[must_use]
fn swap_all_samples(samples: &[u8]) -> Vec<u8> {
    if samples.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(samples.len());
    for (i, col) in samples.split(|&b| b == b'\t').enumerate() {
        if i > 0 {
            out.push(b'\t');
        }
        out.extend_from_slice(&swap_sample_gt(col));
    }
    out
}

/// Formats an `f64` for INFO output, trimming trailing zeros (so `0.75` not
/// `0.750000`).
fn fmt_float(x: f64) -> String {
    let mut s = format!("{x:.6}");
    if s.contains('.') {
        while s.ends_with('0') {
            s.pop();
        }
        if s.ends_with('.') {
            s.pop();
        }
    }
    s
}

/// Reverses AF-like INFO fields for a REF/ALT swap: fraction keys become `1-x`,
/// count keys become `AN-x`. Unrecognized keys pass through unchanged.
#[must_use]
pub fn reverse_info(info: &[u8], config: &AuditConfig) -> Vec<u8> {
    if info == b"." || info.is_empty() {
        return info.to_vec();
    }
    // First pass: find AN for count-complement.
    let an: Option<f64> = info.split(|&b| b == b';').find_map(|entry| {
        kv(entry).and_then(|(k, v)| (k == config.an_key).then(|| parse_num(v)).flatten())
    });

    let mut out = Vec::with_capacity(info.len());
    for (i, entry) in info.split(|&b| b == b';').enumerate() {
        if i > 0 {
            out.push(b';');
        }
        match kv(entry) {
            Some((key, val)) if config.af_fraction_keys.iter().any(|k| k == key) => {
                out.extend_from_slice(key);
                out.push(b'=');
                out.extend_from_slice(map_values(val, |x| 1.0 - x).as_bytes());
            }
            Some((key, val)) if config.af_count_keys.iter().any(|k| k == key) => {
                out.extend_from_slice(key);
                out.push(b'=');
                match an {
                    Some(an) => out.extend_from_slice(map_values(val, |x| an - x).as_bytes()),
                    None => out.extend_from_slice(val), // no AN → cannot complement
                }
            }
            _ => out.extend_from_slice(entry),
        }
    }
    out
}

/// Splits an INFO entry into `(key, value)`; flag entries (no `=`) return `None`.
fn kv(entry: &[u8]) -> Option<(&[u8], &[u8])> {
    let eq = entry.iter().position(|&b| b == b'=')?;
    Some((&entry[..eq], &entry[eq + 1..]))
}

fn parse_num(v: &[u8]) -> Option<f64> {
    std::str::from_utf8(v).ok()?.trim().parse().ok()
}

/// Maps a comma-separated numeric list through `f`, re-formatting each value.
fn map_values(val: &[u8], f: impl Fn(f64) -> f64) -> String {
    val.split(|&b| b == b',')
        .map(|v| match parse_num(v) {
            Some(x) => fmt_float(f(x)),
            None => String::from_utf8_lossy(v).into_owned(),
        })
        .collect::<Vec<_>>()
        .join(",")
}

// ---------------------------------------------------------------------------
// Placement + cross-check
// ---------------------------------------------------------------------------

/// A candidate interpretation of the target reference at the mapped locus.
struct Candidate {
    /// What the target reference should equal for this interpretation.
    expect: Vec<u8>,
    /// REF allele to emit if it matches.
    emit_ref: Vec<u8>,
    /// ALT allele to emit if it matches.
    emit_alt: Vec<u8>,
    swapped: bool,
    reverse_complemented: bool,
}

/// Builds the ordered candidate list for a placement, given the mapping strand
/// and the (source, forward) alleles. Order encodes priority: clean before swap.
///
/// The strand comes authoritatively from the chain (via `chainfile`), so we do
/// **not** add a "guess strand inversion" heuristic on a forward mapping: on the
/// forward strand only clean/swap are possible, and on the reverse strand the
/// alleles are reverse-complemented. (Adding revcomp candidates to a forward
/// mapping would make every SNV spuriously match, since {REF, ALT, revcomp(REF),
/// revcomp(ALT)} covers all four bases.)
fn candidates(strand: Strand, sref: &[u8], salt: &[u8]) -> Vec<Candidate> {
    match strand {
        Strand::Forward => vec![
            Candidate {
                expect: sref.to_vec(),
                emit_ref: sref.to_vec(),
                emit_alt: salt.to_vec(),
                swapped: false,
                reverse_complemented: false,
            },
            Candidate {
                expect: salt.to_vec(),
                emit_ref: salt.to_vec(),
                emit_alt: sref.to_vec(),
                swapped: true,
                reverse_complemented: false,
            },
        ],
        Strand::Reverse => {
            let rc_ref = reverse_complement(sref);
            let rc_alt = reverse_complement(salt);
            vec![
                Candidate {
                    expect: rc_ref.clone(),
                    emit_ref: rc_ref.clone(),
                    emit_alt: rc_alt.clone(),
                    swapped: false,
                    reverse_complemented: true,
                },
                Candidate {
                    expect: rc_alt.clone(),
                    emit_ref: rc_alt,
                    emit_alt: rc_ref,
                    swapped: true,
                    reverse_complemented: true,
                },
            ]
        }
    }
}

/// Fetches `[start, end)`, stopping early at the contig end (unlike
/// [`ReferenceSequence::fetch`], which returns `None` for any out-of-range
/// position). Used for realignment/repeat windows that may overhang a boundary.
fn fetch_clamped(target: &impl ReferenceSequence, contig: &[u8], start: u64, end: u64) -> Vec<u8> {
    let mut out = Vec::new();
    let mut p = start;
    while p < end {
        match target.base_at(contig, p) {
            Some(b) => out.push(b),
            None => break,
        }
        p += 1;
    }
    out
}

/// Realigns a chain-gap indel by Needleman-Wunsch search in a bounded window,
/// returning the corrected 0-based target start for the (strand-oriented) REF
/// allele.
///
/// The chain has already pinned the *approximate* target anchor (`approx_pos`,
/// the mapped start of the first segment), so global uniqueness is the wrong
/// test: a short REF allele recurs many times within a ±window, which would make
/// every small indel "ambiguous" and drop it. Instead we take the best-scoring
/// exact match and, among equally-good candidates, the one **nearest the
/// chain-predicted anchor** — the flanks that mapped tell us where the anchor
/// should be. `None` only when no exact match exists in the window at all.
fn realign_anchor(
    target: &impl ReferenceSequence,
    contig: &[u8],
    approx_pos: u64,
    oriented_ref: &[u8],
    window: u64,
) -> Option<u64> {
    let l = oriented_ref.len() as u64;
    let start = approx_pos.saturating_sub(window);
    let end = approx_pos + l + window;
    // Clamped fetch: the window may run off the contig end near a boundary.
    let tw = fetch_clamped(target, contig, start, end);
    if tw.len() < oriented_ref.len() {
        return None;
    }

    let perfect = oriented_ref.len() as i32; // NW score of an exact match
    let expected = (approx_pos - start) as i64; // predicted anchor offset in window
                                                // Maximize (score, then proximity to the predicted anchor).
    let mut best: Option<(i32, u64, usize)> = None; // (score, distance, offset)
    for i in 0..=(tw.len() - oriented_ref.len()) {
        let score = nw_score(oriented_ref, &tw[i..i + oriented_ref.len()]);
        let dist = (i as i64 - expected).unsigned_abs();
        let better = match best {
            None => true,
            Some((bs, bd, _)) => score > bs || (score == bs && dist < bd),
        };
        if better {
            best = Some((score, dist, i));
        }
    }
    // Require the winner to be an exact anchor match (we never place an indel
    // where the target reference differs); ties already broken by proximity.
    match best {
        Some((score, _, i)) if score == perfect => Some(start + i as u64),
        _ => None,
    }
}

/// Resolves a [`LiftResult`] into a target [`Mapped`] placement, realigning
/// chain-gap indels rather than dropping them.
fn resolve_placement(
    lift: &LiftResult,
    target: &impl ReferenceSequence,
    sref: &[u8],
    salt: &[u8],
    config: &AuditConfig,
) -> Mapped {
    match lift {
        LiftResult::Mapped(t) => Mapped::Placed {
            target_chrom: t.contig.clone(),
            target_pos: t.start,
            strand: t.strand,
            realigned: false,
        },
        LiftResult::NoChain => Mapped::Unplaced {
            reason: ReasonCode::NoTarget,
        },
        LiftResult::MultiBlock(segs) => {
            // Only indels are expected to straddle a gap; try to recover them.
            if !is_indel(sref, salt) || segs.is_empty() {
                return Mapped::Unplaced {
                    reason: ReasonCode::IndelStraddlesMultipleIntervals,
                };
            }
            let anchor = &segs[0];
            let oriented_ref = match anchor.strand {
                Strand::Forward => sref.to_vec(),
                Strand::Reverse => reverse_complement(sref),
            };
            match realign_anchor(
                target,
                anchor.contig.as_bytes(),
                anchor.start,
                &oriented_ref,
                config.realign_window,
            ) {
                Some(pos) => Mapped::Placed {
                    target_chrom: anchor.contig.clone(),
                    target_pos: pos,
                    strand: anchor.strand,
                    realigned: true,
                },
                None => Mapped::Unplaced {
                    reason: ReasonCode::CannotLiftOver,
                },
            }
        }
    }
}

/// The rewritten fields + flags produced by a successful cross-check.
struct AuditOutcome {
    target_chrom: String,
    target_pos_0based: u64,
    emit_ref: Vec<u8>,
    emit_alt: Vec<u8>,
    flags: Vec<ReasonCode>,
    /// `Some` if the record was rejected rather than emitted.
    rejected: Option<ReasonCode>,
}

/// A resolved target placement handed to [`cross_check`].
struct PlacedTarget<'a> {
    chrom: &'a str,
    pos: u64,
    strand: Strand,
    realigned: bool,
}

/// Cross-checks a `Placed` mapping against the target reference and decides the
/// final rewrite (clean / swap / strand) or rejection.
fn cross_check(
    placed: &PlacedTarget<'_>,
    sref: &[u8],
    salt: &[u8],
    target: &impl ReferenceSequence,
    config: &AuditConfig,
) -> AuditOutcome {
    let &PlacedTarget {
        chrom: placed_chrom,
        pos: target_pos,
        strand,
        realigned,
    } = placed;
    let contig = placed_chrom.as_bytes();
    let base_flags = |extra: &[ReasonCode]| {
        let mut f: Vec<ReasonCode> = Vec::new();
        if realigned {
            f.push(ReasonCode::RealignedAnchor);
        }
        f.extend_from_slice(extra);
        f
    };

    for cand in candidates(strand, sref, salt) {
        if cand.swapped && !config.swap_enabled {
            continue; // --no-swap: never accept a swap interpretation.
        }
        let Some(win) = target.fetch(contig, target_pos, target_pos + cand.expect.len() as u64)
        else {
            continue;
        };
        if win == cand.expect {
            let mut extra = Vec::new();
            if cand.swapped {
                extra.push(ReasonCode::SwappedAlleles);
            }
            if cand.reverse_complemented {
                extra.push(ReasonCode::ReverseComplementedAlleles);
            }
            return AuditOutcome {
                target_chrom: placed_chrom.to_string(),
                target_pos_0based: target_pos,
                emit_ref: cand.emit_ref,
                emit_alt: cand.emit_alt,
                flags: base_flags(&extra),
                rejected: None,
            };
        }
    }

    // Nothing matched: reference mismatch, or STR ambiguity in a repeat context.
    let window = fetch_clamped(
        target,
        contig,
        target_pos.saturating_sub(8),
        target_pos + sref.len() as u64 + 8,
    );
    let reason = if !window.is_empty() && repeat_period(&window).is_some() {
        ReasonCode::StrAmbiguous
    } else {
        ReasonCode::MismatchedRefAllele
    };
    AuditOutcome {
        target_chrom: placed_chrom.to_string(),
        target_pos_0based: target_pos,
        emit_ref: sref.to_vec(),
        emit_alt: salt.to_vec(),
        flags: Vec::new(),
        rejected: Some(reason),
    }
}

/// Audits a normalized record against the target reference, consuming it and
/// producing the final [`VariantRecord<Audited>`].
///
/// `lift` is the [`LiftResult`] from [`crate::ChainMachine::lift_interval`] for
/// this record; `target` is the target-assembly reference; `buffer` is the
/// shared input buffer the record's span fields resolve against.
#[must_use]
pub fn audit(
    record: VariantRecord<Normalized>,
    lift: &LiftResult,
    target: &impl ReferenceSequence,
    config: &AuditConfig,
    buffer: &[u8],
) -> VariantRecord<Audited> {
    let sref = record.ref_allele().resolve(buffer).to_vec();
    let salt = record.alt_allele().resolve(buffer).to_vec();

    let placement = resolve_placement(lift, target, &sref, &salt, config);

    match placement {
        Mapped::Unplaced { reason } => {
            // Keep source coordinates for the rejected report; carry the reason.
            let mapped = record.into_mapped(Mapped::Unplaced { reason });
            mapped.into_audited(Audited {
                flags: Vec::new(),
                rejected: Some(reason),
            })
        }
        Mapped::Placed {
            target_chrom,
            target_pos,
            strand,
            realigned,
        } => {
            let outcome = cross_check(
                &PlacedTarget {
                    chrom: &target_chrom,
                    pos: target_pos,
                    strand,
                    realigned,
                },
                &sref,
                &salt,
                target,
                config,
            );
            let mut mapped = record.into_mapped(Mapped::Placed {
                target_chrom: target_chrom.clone(),
                target_pos,
                strand,
                realigned,
            });

            if outcome.rejected.is_none() {
                // Rewrite the record onto its target coordinate and alleles.
                mapped.set_chrom(Bytes::owned(outcome.target_chrom.into_bytes()));
                mapped.set_pos(outcome.target_pos_0based + 1); // 0-based → 1-based POS
                mapped.set_ref_allele(Bytes::owned(outcome.emit_ref));
                mapped.set_alt_allele(Bytes::owned(outcome.emit_alt));

                if outcome.flags.contains(&ReasonCode::SwappedAlleles) {
                    let info = reverse_info(mapped.info().resolve(buffer), config);
                    let samples = swap_all_samples(mapped.samples().resolve(buffer));
                    mapped.set_info(Bytes::owned(info));
                    mapped.set_samples(Bytes::owned(samples));
                }
            }

            mapped.into_audited(Audited {
                flags: outcome.flags,
                rejected: outcome.rejected,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::byte_span::Bytes;
    use crate::liftover::TargetInterval;
    use crate::normalizer::SliceReference;
    use crate::typestate::{Raw, VariantRecord};

    fn rec(pos: u64, r: &[u8], a: &[u8], info: &[u8], samples: &[u8]) -> VariantRecord<Normalized> {
        // Build a Raw record with owned fields, then normalize with an empty
        // reference (alleles are already canonical for these tests).
        let raw = VariantRecord::<Raw>::new_raw(
            Bytes::owned(&b"chr1"[..]),
            pos,
            Bytes::owned(&b"."[..]),
            Bytes::owned(r),
            Bytes::owned(a),
            None,
            Bytes::owned(info),
            Bytes::owned(&b"GT"[..]),
            Bytes::owned(samples),
        );
        let refseq = SliceReference {
            contig: b"chr1",
            sequence: b"",
        };
        raw.into_normalized(&[], &refseq, false)
    }

    fn target(seq: &'static [u8]) -> SliceReference<'static> {
        SliceReference {
            contig: b"chrT",
            sequence: seq,
        }
    }

    fn mapped(contig: &str, start: u64, end: u64, strand: Strand) -> LiftResult {
        LiftResult::Mapped(TargetInterval {
            contig: contig.to_string(),
            start,
            end,
            strand,
        })
    }

    // --- Pitfall 1: REF/ALT swap for SNVs AND indels ------------------------

    #[test]
    fn test_indel_ref_alt_swap() {
        // Source deletion REF=AT ALT=A. On the target this is an insertion: the
        // target reference is "A" (= source ALT) then a non-T base, so the clean
        // interpretation (target=="AT") fails and the swap (target=="A") wins.
        // This is the indel swap Picard/CrossMap drop. AF/AC reversed, GT repaired.
        let record = rec(1, b"AT", b"A", b"AF=0.25;AC=1;AN=4", b"1/1");
        let tgt = target(b"ACGGGGGG"); // "A" at 0, "C" at 1 → not "AT"
        let out = audit(
            record,
            &mapped("chrT", 0, 2, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );

        assert!(out.audit().is_lifted());
        assert!(out.audit().flags.contains(&ReasonCode::SwappedAlleles));
        assert_eq!(out.ref_allele().resolve(&[]), b"A");
        assert_eq!(out.alt_allele().resolve(&[]), b"AT");
        // GT repaired 1/1 -> 0/0; AF 0.25 -> 0.75; AC 1 -> AN-AC = 3.
        assert_eq!(out.samples().resolve(&[]), b"0/0");
        assert_eq!(out.info().resolve(&[]), b"AF=0.75;AC=3;AN=4");
    }

    #[test]
    fn snv_ref_alt_swap_repairs_genotypes() {
        // SNV REF=G ALT=A but target reference has A → swap.
        let record = rec(1, b"G", b"A", b"AF=0.1", b"0/0\t0/1\t1/1\t./.");
        let tgt = target(b"AC");
        let out = audit(
            record,
            &mapped("chrT", 0, 1, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(out.audit().flags.contains(&ReasonCode::SwappedAlleles));
        assert_eq!(out.ref_allele().resolve(&[]), b"A");
        assert_eq!(out.alt_allele().resolve(&[]), b"G");
        // 0/0->1/1, 0/1->1/0, 1/1->0/0, ./. untouched.
        assert_eq!(out.samples().resolve(&[]), b"1/1\t1/0\t0/0\t./.");
        assert_eq!(out.info().resolve(&[]), b"AF=0.9");
    }

    #[test]
    fn no_swap_config_rejects_instead_of_swapping() {
        let record = rec(1, b"G", b"A", b".", b"0/1");
        let tgt = target(b"AC");
        let cfg = AuditConfig {
            swap_enabled: false,
            ..AuditConfig::default()
        };
        let out = audit(
            record,
            &mapped("chrT", 0, 1, Strand::Forward),
            &tgt,
            &cfg,
            &[],
        );
        assert!(!out.audit().is_lifted());
        assert_eq!(out.audit().rejected, Some(ReasonCode::MismatchedRefAllele));
    }

    // --- Pitfall 2 & 3: chain-gap realignment / multiblock rejection --------

    #[test]
    fn test_chain_gap_anchor_realignment() {
        // An indel whose interval straddles a chain gap (MultiBlock). The 5'
        // anchor maps near pos 3; the true REF "AT" sits at target pos 5 and is
        // recovered by NW search within the window.
        let record = rec(10, b"AT", b"A", b".", b"0/1"); // deletion
        let tgt = target(b"GGGGGATCCCC"); // "AT" at index 5
        let segs = LiftResult::MultiBlock(vec![
            TargetInterval {
                contig: "chrT".to_string(),
                start: 3,
                end: 4,
                strand: Strand::Forward,
            },
            TargetInterval {
                contig: "chrT".to_string(),
                start: 8,
                end: 9,
                strand: Strand::Forward,
            },
        ]);
        let out = audit(record, &segs, &tgt, &AuditConfig::default(), &[]);
        assert!(out.audit().is_lifted(), "should realign, not drop");
        assert!(out.audit().flags.contains(&ReasonCode::RealignedAnchor));
        assert_eq!(out.pos(), 6); // 0-based 5 -> 1-based POS 6
        assert_eq!(out.ref_allele().resolve(&[]), b"AT");
    }

    #[test]
    fn test_chain_gap_realign_disambiguates_repeated_ref() {
        // REF="AT" recurs in the target window (index 2 and index 6). The chain
        // predicts the anchor near index 2, so realignment must place it there.
        // The old global-uniqueness rule wrongly rejected this as ambiguous.
        let record = rec(10, b"AT", b"A", b".", b"0/1");
        let tgt = target(b"GGATCCATGG"); // "AT" at index 2 and index 6
        let segs = LiftResult::MultiBlock(vec![
            TargetInterval {
                contig: "chrT".to_string(),
                start: 2,
                end: 3,
                strand: Strand::Forward,
            },
            TargetInterval {
                contig: "chrT".to_string(),
                start: 5,
                end: 6,
                strand: Strand::Forward,
            },
        ]);
        let out = audit(record, &segs, &tgt, &AuditConfig::default(), &[]);
        assert!(
            out.audit().is_lifted(),
            "recurring REF must not be rejected"
        );
        assert!(out.audit().flags.contains(&ReasonCode::RealignedAnchor));
        assert_eq!(out.pos(), 3); // 0-based 2 -> 1-based 3 (nearest the predicted anchor)
        assert_eq!(out.ref_allele().resolve(&[]), b"AT");
    }

    #[test]
    fn test_multiblock_indel_rejection() {
        // MultiBlock where the REF allele cannot be uniquely found in the window
        // → rejected (not silently dropped).
        let record = rec(10, b"AT", b"A", b".", b"0/1");
        let tgt = target(b"GGGGGGGGGGGG"); // no "AT" anywhere
        let segs = LiftResult::MultiBlock(vec![TargetInterval {
            contig: "chrT".to_string(),
            start: 3,
            end: 4,
            strand: Strand::Forward,
        }]);
        let out = audit(record, &segs, &tgt, &AuditConfig::default(), &[]);
        assert!(!out.audit().is_lifted());
        assert_eq!(out.audit().rejected, Some(ReasonCode::CannotLiftOver));
    }

    // --- Pitfall 4: STR ambiguity -------------------------------------------

    #[test]
    fn test_str_ambiguity() {
        // Target locus is a CA-repeat and neither allele matches at the mapped
        // position → StrAmbiguous rather than a silent MismatchedRefAllele.
        let record = rec(10, b"G", b"T", b".", b"0/1"); // neither G nor T present
        let tgt = target(b"CACACACACACA");
        let out = audit(
            record,
            &mapped("chrT", 4, 5, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(!out.audit().is_lifted());
        assert_eq!(out.audit().rejected, Some(ReasonCode::StrAmbiguous));
    }

    // --- Pitfall 5: contig / reference mismatch -----------------------------

    #[test]
    fn test_contig_prefix_mismatch() {
        // The mapped contig name doesn't exist in the target reference (e.g. a
        // "chr" vs "" naming mismatch): the fetch fails, so no candidate matches
        // and the record is rejected — never silently emitted at a wrong locus.
        let record = rec(1, b"G", b"A", b".", b"0/1");
        let tgt = SliceReference {
            contig: b"21",
            sequence: b"GATTACA",
        };
        let out = audit(
            record,
            &mapped("chr21", 0, 1, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(!out.audit().is_lifted());
        assert_eq!(out.audit().rejected, Some(ReasonCode::MismatchedRefAllele));
    }

    // --- Pitfall 6: zero-width insertion boundary ---------------------------

    #[test]
    fn test_zero_width_insertion_boundary() {
        // A pure insertion keeps a 1-base REF anchor (REF="C", ALT="CG"). The
        // anchor base maps and the target reference has "C" at the locus → clean
        // lift with the insertion intact and correct 1-based POS.
        let record = rec(1, b"C", b"CG", b".", b"0/1");
        let tgt = target(b"TTCTT"); // "C" at index 2
        let out = audit(
            record,
            &mapped("chrT", 2, 3, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(out.audit().is_lifted());
        assert!(out.audit().flags.is_empty());
        assert_eq!(out.pos(), 3); // 0-based 2 -> 1-based 3
        assert_eq!(out.ref_allele().resolve(&[]), b"C");
        assert_eq!(out.alt_allele().resolve(&[]), b"CG");
    }

    // --- Pitfall 7: round-trip lift-back ------------------------------------

    #[test]
    fn test_roundtrip_liftback() {
        // Clean forward SNV: target reference matches REF exactly. Auditing must
        // preserve the variant unchanged (the fixed point a round trip relies on).
        let record = rec(1, b"G", b"A", b"AF=0.3", b"0/1");
        let tgt = target(b"TGA"); // "G" at index 1
        let out = audit(
            record,
            &mapped("chrT", 1, 2, Strand::Forward),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(out.audit().is_lifted());
        assert!(out.audit().flags.is_empty());
        assert_eq!(out.ref_allele().resolve(&[]), b"G");
        assert_eq!(out.alt_allele().resolve(&[]), b"A");
        assert_eq!(out.pos(), 2);
        assert_eq!(out.info().resolve(&[]), b"AF=0.3"); // unchanged (no swap)
    }

    // --- Strand inversion ---------------------------------------------------

    #[test]
    fn reverse_strand_snv_is_reverse_complemented() {
        // Source SNV REF=C ALT=G through a reverse-strand chain. Target forward
        // reference is revcomp(C)=G at the locus → emit revcomp alleles.
        let record = rec(1, b"C", b"G", b".", b"0/1");
        let tgt = target(b"AGT"); // revcomp(C)=G at index 1
        let out = audit(
            record,
            &mapped("chrT", 1, 2, Strand::Reverse),
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(out.audit().is_lifted());
        assert!(out
            .audit()
            .flags
            .contains(&ReasonCode::ReverseComplementedAlleles));
        assert_eq!(out.ref_allele().resolve(&[]), b"G"); // revcomp(C)
        assert_eq!(out.alt_allele().resolve(&[]), b"C"); // revcomp(G)
    }

    // --- NoChain rejection --------------------------------------------------

    #[test]
    fn no_chain_is_rejected_as_no_target() {
        let record = rec(1, b"G", b"A", b".", b"0/1");
        let tgt = target(b"GATTACA");
        let out = audit(
            record,
            &LiftResult::NoChain,
            &tgt,
            &AuditConfig::default(),
            &[],
        );
        assert!(!out.audit().is_lifted());
        assert_eq!(out.audit().rejected, Some(ReasonCode::NoTarget));
    }

    // --- Unit tests for helpers ---------------------------------------------

    #[test]
    fn reverse_complement_works() {
        assert_eq!(reverse_complement(b"ATGC"), b"GCAT");
        assert_eq!(reverse_complement(b"AATN"), b"NATT");
    }

    #[test]
    fn swap_gt_handles_all_forms() {
        assert_eq!(swap_sample_gt(b"0/0"), b"1/1");
        assert_eq!(swap_sample_gt(b"1/1"), b"0/0");
        assert_eq!(swap_sample_gt(b"0/1"), b"1/0");
        assert_eq!(swap_sample_gt(b"0|1"), b"1|0");
        assert_eq!(swap_sample_gt(b"./."), b"./.");
        assert_eq!(swap_sample_gt(b"1/2"), b"0/2"); // only 0<->1 flipped
        assert_eq!(swap_sample_gt(b"0/1:35:9"), b"1/0:35:9"); // subfields kept
    }

    #[test]
    fn repeat_period_detects_tandem() {
        assert_eq!(repeat_period(b"CACACACA"), Some(2));
        assert_eq!(repeat_period(b"AAAAAA"), Some(1));
        assert_eq!(repeat_period(b"GATTACA"), None);
    }
}
