//! Variant normalization (Phase 3): multi-allelic decomposition and indel
//! left-alignment / maximal extension.
//!
//! Two independent operations live here, both pure Rust (no genomics crates):
//!
//! * [`decompose`] splits a multi-allelic record into one bi-allelic
//!   [`VariantRecord<Raw>`] per ALT, preserving the original ALT ordinal so
//!   genotypes can be reconstructed later.
//! * [`left_align`] rewrites a bi-allelic locus into its unique canonical form
//!   following the Tan, Abecasis & Kang (2015) algorithm ("Unified
//!   representation of genetic variants"), the same normalization `bcftools
//!   norm` and `vt normalize` implement: trim the shared suffix (keeping a VCF
//!   anchor base) and shift the variant as far left as the reference allows.
//!
//! Left-alignment needs the *source* reference sequence (to know which base to
//! borrow when shifting into a homopolymer/repeat). That is abstracted behind
//! [`ReferenceSequence`] so this module stays free of FASTA I/O; the real
//! `noodles-fasta`-backed implementation is wired in a later phase, and tests
//! use a trivial in-memory slice.

use crate::byte_span::Bytes;
use crate::typestate::{Raw, VariantRecord};

/// Read-only access to a reference assembly (source *or* target). Used by
/// [`left_align`] to borrow the base 5' of a variant, and by the auditor to
/// cross-check mapped coordinates against the target FASTA.
pub trait ReferenceSequence {
    /// Returns the base at 0-based `pos` on `contig`, or `None` if the position
    /// or contig is out of range. Bases are expected uppercase (`A/C/G/T/N`),
    /// matching how alleles are compared.
    fn base_at(&self, contig: &[u8], pos: u64) -> Option<u8>;

    /// Fetches the half-open range `[start, end)` on `contig`, returning `None`
    /// if any position is out of range (a partial fetch is never returned, so
    /// callers can treat `None` as "off the end of the contig").
    fn fetch(&self, contig: &[u8], start: u64, end: u64) -> Option<Vec<u8>> {
        if end < start {
            return None;
        }
        (start..end).map(|p| self.base_at(contig, p)).collect()
    }
}

/// A `&[u8]` reference for a single contig, keyed by name — the minimal
/// [`ReferenceSequence`] used in tests and simple callers.
#[derive(Debug, Clone, Copy)]
pub struct SliceReference<'a> {
    /// Contig name this slice represents.
    pub contig: &'a [u8],
    /// Full 0-based contig sequence.
    pub sequence: &'a [u8],
}

impl ReferenceSequence for SliceReference<'_> {
    fn base_at(&self, contig: &[u8], pos: u64) -> Option<u8> {
        if contig != self.contig {
            return None;
        }
        usize::try_from(pos)
            .ok()
            .and_then(|i| self.sequence.get(i).copied())
    }
}

/// The canonical form of a bi-allelic locus after [`left_align`].
///
/// Positions are 0-based, matching the internal coordinate convention.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    /// 0-based reference position of the first REF base after normalization.
    pub pos: u64,
    /// Rewritten REF allele.
    pub ref_allele: Vec<u8>,
    /// Rewritten ALT allele.
    pub alt_allele: Vec<u8>,
    /// Net **leftward** shift in bases (`old_pos - new_pos`). Positive means the
    /// variant moved left (e.g. into a repeat); negative means the input carried
    /// redundant leading bases and parsimony trimming moved the anchor right;
    /// zero means it was already canonical.
    pub shift: i64,
}

/// Left-aligns and minimally represents a bi-allelic locus per Tan et al. 2015.
///
/// `pos` is the 0-based position of the first REF base. `ref_allele` and
/// `alt_allele` are the (already bi-allelic) alleles. The reference is consulted
/// only to borrow the base 5' of the variant while shifting; it is assumed
/// consistent with `ref_allele` (as `bcftools norm --check-ref` would ensure).
///
/// The invariant `ref.len() - alt.len()` (the indel size) is preserved. SNVs and
/// loci whose alleles differ at their last base are returned trimmed but not
/// shifted.
#[must_use]
pub fn left_align(
    reference: &impl ReferenceSequence,
    contig: &[u8],
    pos: u64,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> Alignment {
    let mut r = ref_allele.to_vec();
    let mut a = alt_allele.to_vec();
    let mut pos = pos;
    let start = pos;

    // Identical alleles are not a variant — nothing to normalize.
    if r == a {
        return Alignment {
            pos,
            ref_allele: r,
            alt_allele: a,
            shift: 0,
        };
    }

    // Trim the shared rightmost base; when doing so would empty an allele,
    // borrow the reference base immediately to the left first (this is the
    // "shift left" step). Repeat until the last bases differ.
    loop {
        match (r.last().copied(), a.last().copied()) {
            (Some(rl), Some(al)) if rl == al => {
                if r.len() == 1 || a.len() == 1 {
                    // Would empty an allele: extend one base to the left.
                    if pos == 0 {
                        break; // at contig start — cannot shift further.
                    }
                    let Some(base) = reference.base_at(contig, pos - 1) else {
                        break; // reference unavailable — stop shifting.
                    };
                    r.insert(0, base);
                    a.insert(0, base);
                    pos -= 1;
                }
                r.pop();
                a.pop();
            }
            _ => break,
        }
    }

    // Trim redundant shared leading bases, keeping one anchor base on each side.
    while r.len() >= 2 && a.len() >= 2 && r[0] == a[0] {
        r.remove(0);
        a.remove(0);
        pos += 1;
    }

    let shift = start as i64 - pos as i64;
    Alignment {
        pos,
        ref_allele: r,
        alt_allele: a,
        shift,
    }
}

/// One bi-allelic record produced by decomposing a multi-allelic site, tagged
/// with the ALT ordinal it came from so per-sample genotypes can be
/// reconstructed downstream.
#[derive(Debug, Clone, PartialEq)]
pub struct Decomposed {
    /// The bi-allelic record (single ALT).
    pub record: VariantRecord<Raw>,
    /// 1-based index of this ALT within the original record's ALT list. In VCF
    /// genotype encoding this allele is `alt_index` (REF is `0`).
    pub alt_index: usize,
    /// Total number of ALT alleles in the original record.
    pub alt_count: usize,
}

impl Decomposed {
    /// Whether the source record actually had more than one ALT (i.e. this
    /// record is the product of a real decomposition). Feeds `Normalized`'s
    /// `is_decomposed`.
    #[must_use]
    pub fn is_decomposed(&self) -> bool {
        self.alt_count > 1
    }
}

/// Splits a (possibly multi-allelic) [`VariantRecord<Raw>`] into one bi-allelic
/// record per comma-separated ALT allele.
///
/// `buffer` is the shared input buffer the record's [`Bytes`] fields resolve
/// against. The ALT field is split on `,`; every other field (CHROM, POS, ID,
/// REF, QUAL, INFO, FORMAT, samples) is carried through unchanged. A single-ALT
/// record yields exactly one `Decomposed` with `alt_count == 1`.
///
/// Genotype *values* are not rewritten here — that is the auditor/writer's job;
/// this step only preserves the ordinal needed to do so.
#[must_use]
pub fn decompose(record: &VariantRecord<Raw>, buffer: &[u8]) -> Vec<Decomposed> {
    let alt_field = record.alt_allele().resolve(buffer);
    let alts: Vec<&[u8]> = alt_field.split(|&b| b == b',').collect();
    let alt_count = alts.len();

    alts.into_iter()
        .enumerate()
        .map(|(i, alt)| {
            let record = VariantRecord::new_raw(
                record.chrom().clone(),
                record.pos(),
                record.id().clone(),
                record.ref_allele().clone(),
                Bytes::owned(alt),
                record.qual(),
                record.info().clone(),
                record.format().clone(),
                record.samples().clone(),
            );
            Decomposed {
                record,
                alt_index: i + 1,
                alt_count,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::byte_span::ByteSpan;

    fn align(seq: &[u8], pos: u64, r: &[u8], a: &[u8]) -> Alignment {
        let reference = SliceReference {
            contig: b"chr1",
            sequence: seq,
        };
        left_align(&reference, b"chr1", pos, r, a)
    }

    // --- Left-alignment vectors (semantics per Tan 2015 / bcftools norm) -----

    #[test]
    fn snv_is_unchanged() {
        // A pure SNV: last bases differ, nothing to trim or shift.
        let al = align(b"ACGT", 1, b"C", b"G");
        assert_eq!(
            (al.pos, al.ref_allele, al.alt_allele, al.shift),
            (1, b"C".to_vec(), b"G".to_vec(), 0)
        );
    }

    #[test]
    fn mnv_right_trims_to_snv() {
        // REF=AT ALT=GT -> trim shared T -> A/G at same pos.
        let al = align(b"CATG", 1, b"AT", b"GT");
        assert_eq!(
            (al.ref_allele.as_slice(), al.alt_allele.as_slice()),
            (&b"A"[..], &b"G"[..])
        );
        assert_eq!(al.pos, 1);
    }

    #[test]
    fn deletion_shifts_left_through_homopolymer() {
        // Reference ATTTTTA. A single-T deletion given non-canonically at pos 4
        // (REF="TT", ALT="T") left-aligns to pos 0 (REF="AT", ALT="A").
        let al = align(b"ATTTTTA", 4, b"TT", b"T");
        assert_eq!(al.pos, 0);
        assert_eq!(al.ref_allele, b"AT");
        assert_eq!(al.alt_allele, b"A");
        assert_eq!(al.shift, 4); // moved 4 bases left
    }

    #[test]
    fn insertion_shifts_left_through_homopolymer() {
        // Reference GAAAAT. A single-A insertion given at pos 3 (REF="A",
        // ALT="AA") left-aligns to pos 0 (REF="G", ALT="GA").
        let al = align(b"GAAAAT", 3, b"A", b"AA");
        assert_eq!(al.pos, 0);
        assert_eq!(al.ref_allele, b"G");
        assert_eq!(al.alt_allele, b"GA");
        assert_eq!(al.shift, 3);
    }

    #[test]
    fn str_dinucleotide_repeat_left_aligns_to_start() {
        // Reference GACACACACG: an AC/CA repeat spans [1..9). A one-unit ("CA")
        // deletion given deep in the repeat (pos 3, REF="ACA", ALT="A") must
        // normalize to the single leftmost representation (pos 0).
        let al = align(b"GACACACACG", 3, b"ACA", b"A");
        assert_eq!(al.pos, 0);
        assert_eq!(al.ref_allele, b"GAC");
        assert_eq!(al.alt_allele, b"G");
        assert_eq!(al.shift, 3);
    }

    #[test]
    fn already_left_aligned_has_zero_shift() {
        let al = align(b"ATTTTTA", 0, b"AT", b"A");
        assert_eq!(al.pos, 0);
        assert_eq!(al.shift, 0);
        assert_eq!(
            (al.ref_allele.as_slice(), al.alt_allele.as_slice()),
            (&b"AT"[..], &b"A"[..])
        );
    }

    #[test]
    fn indel_at_contig_start_cannot_shift_past_zero() {
        // Reference TTTTA. Deletion with anchor already at pos 0 has nowhere to
        // go — must not underflow the position.
        let al = align(b"TTTTA", 0, b"TT", b"T");
        assert_eq!(al.pos, 0);
        assert_eq!(al.shift, 0);
        assert_eq!(al.ref_allele, b"TT");
        assert_eq!(al.alt_allele, b"T");
    }

    #[test]
    fn non_parsimonious_input_trims_redundant_leading_bases() {
        // REF="CAT" ALT="CA": the deleted T at pos 12 is unique (ref[11]='A'),
        // so no left shift; parsimony trims the redundant leading "C".
        let al = align(b"..........CAT.", 10, b"CAT", b"CA");
        assert_eq!(al.pos, 11);
        assert_eq!(al.ref_allele, b"AT");
        assert_eq!(al.alt_allele, b"A");
        assert_eq!(al.shift, -1); // net rightward (parsimony)
    }

    #[test]
    fn indel_size_invariant_is_preserved() {
        let al = align(b"GAAAAT", 3, b"A", b"AA");
        assert_eq!(al.ref_allele.len() as i64 - al.alt_allele.len() as i64, -1);
        let al = align(b"ATTTTTA", 4, b"TT", b"T");
        assert_eq!(al.ref_allele.len() as i64 - al.alt_allele.len() as i64, 1);
    }

    #[test]
    fn two_adjacent_indels_normalize_independently() {
        // Reference: A TT C AA G  -> "ATTCAAG". A T-deletion and an A-insertion
        // sit next to each other; each normalizes without reference to the other.
        let seq = b"ATTCAAG";
        let del = align(seq, 1, b"TT", b"T"); // delete one T from the TT run
        assert_eq!(
            (
                del.pos,
                del.ref_allele.as_slice(),
                del.alt_allele.as_slice()
            ),
            (0, &b"AT"[..], &b"A"[..])
        );
        let ins = align(seq, 5, b"A", b"AA"); // insert one A into the AA run
        assert_eq!(ins.pos, 3); // shifts left to the anchor C at pos 3
        assert_eq!(
            (ins.ref_allele.as_slice(), ins.alt_allele.as_slice()),
            (&b"C"[..], &b"CA"[..])
        );
    }

    // --- Decomposition ------------------------------------------------------

    fn raw_multiallelic(alt_span: ByteSpan) -> VariantRecord<Raw> {
        VariantRecord::new_raw(
            ByteSpan::new(0, 4).into(), // "chr1"
            100,
            Bytes::owned(&b"."[..]),
            Bytes::owned(&b"C"[..]),
            alt_span.into(),
            None,
            Bytes::owned(&b"."[..]),
            Bytes::owned(&b"GT"[..]),
            Bytes::owned(&b"1/2"[..]),
        )
    }

    #[test]
    fn decompose_splits_multiallelic_preserving_order_and_ordinals() {
        // buffer: "chr1..............A,AT,ATT"
        let buf = b"chr1__________A,AT,ATT";
        let alt = ByteSpan::new(14, 22); // "A,AT,ATT"
        assert_eq!(alt.of(buf), b"A,AT,ATT");
        let rec = raw_multiallelic(alt);

        let parts = decompose(&rec, buf);
        assert_eq!(parts.len(), 3);
        let alts: Vec<&[u8]> = parts
            .iter()
            .map(|d| d.record.alt_allele().resolve(buf))
            .collect();
        assert_eq!(alts, vec![&b"A"[..], &b"AT"[..], &b"ATT"[..]]);
        assert_eq!(
            parts.iter().map(|d| d.alt_index).collect::<Vec<_>>(),
            vec![1, 2, 3]
        );
        assert!(parts.iter().all(|d| d.alt_count == 3 && d.is_decomposed()));
        // Common fields carried through.
        assert_eq!(parts[0].record.pos(), 100);
        assert_eq!(parts[0].record.ref_allele().resolve(buf), b"C");
    }

    #[test]
    fn decompose_single_alt_is_not_decomposed() {
        let buf = b"chr1__________A";
        let alt = ByteSpan::new(14, 15); // "A"
        let rec = raw_multiallelic(alt);
        let parts = decompose(&rec, buf);
        assert_eq!(parts.len(), 1);
        assert_eq!(parts[0].alt_count, 1);
        assert!(!parts[0].is_decomposed());
        assert_eq!(parts[0].record.alt_allele().resolve(buf), b"A");
    }
}
