//! The streaming liftover pipeline.
//!
//! ```text
//!   parser thread            worker pool (N)             writer thread
//!  ┌────────────┐  RawBatch ┌──────────────┐  OutBatch ┌────────────┐
//!  │ split VCF  │──────────▶│ decompose →  │──────────▶│ reorder by │
//!  │ data lines │  (bounded │ normalize →  │  (bounded │ seq, write │
//!  │ into batch │  channel) │ lift → audit │  channel) │ VCF+report │
//!  └────────────┘           └──────────────┘           └────────────┘
//! ```
//!
//! Batches carry a monotonic sequence number so the single writer can restore
//! input order even though workers finish out of order — clinical VCFs must not
//! be silently reordered. Bounded [`crossbeam_channel`]s provide backpressure so
//! memory stays flat regardless of callset size.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::thread;

use anyhow::Context;
use crossbeam_channel::bounded;
use vlw_core::{audit, decompose, AuditConfig, Bytes, ChainMachine, VariantRecord};
use vlw_core::{Audited, LiftResult};

use crate::parser::{load_input, next_line, parse_line, split_header, RawItem};
use crate::reference::InMemoryReference;

/// Everything needed for one liftover run.
pub struct RunConfig {
    /// UCSC chain file.
    pub chain: PathBuf,
    /// Input VCF (plain or gzip/bgzf).
    pub input: PathBuf,
    /// Lifted output VCF path.
    pub output: PathBuf,
    /// Target-assembly FASTA.
    pub target_fasta: PathBuf,
    /// Optional source-assembly FASTA (enables full indel left-shift).
    pub source_fasta: Option<PathBuf>,
    /// Optional rejected-variants report (TSV).
    pub report: Option<PathBuf>,
    /// Worker thread count.
    pub threads: usize,
    /// Records per batch.
    pub batch_size: usize,
    /// Bounded channel depth.
    pub channel_capacity: usize,
    /// Auditor configuration (realign window, swap enable).
    pub audit: AuditConfig,
}

/// Run summary.
#[derive(Debug, Default, Clone, Copy)]
pub struct Stats {
    /// Records written to the lifted output.
    pub lifted: u64,
    /// Records written to the rejected report.
    pub rejected: u64,
}

/// One batch of parsed records tagged with its input order.
struct RawBatch {
    seq: u64,
    items: Vec<RawItem>,
}

/// A formatted output line destined for either the lifted VCF or the report.
enum OutLine {
    Lifted(Vec<u8>),
    Rejected(Vec<u8>),
}

/// One batch of formatted output lines, tagged with input order.
struct OutBatch {
    seq: u64,
    lines: Vec<OutLine>,
}

/// Executes the full pipeline described in the module docs.
///
/// # Errors
/// Returns an error if any input cannot be loaded or any output cannot be
/// written.
pub fn run(cfg: RunConfig) -> anyhow::Result<Stats> {
    let chain = ChainMachine::from_path(&cfg.chain)
        .with_context(|| format!("loading chain {}", cfg.chain.display()))?;
    let target_ref = InMemoryReference::from_fasta_path(&cfg.target_fasta)?;
    let source_ref = match &cfg.source_fasta {
        Some(p) => InMemoryReference::from_fasta_path(p)?,
        None => InMemoryReference::default(),
    };

    let buffer = load_input(&cfg.input)?;
    let bytes = buffer.as_bytes();
    let layout = split_header(bytes);

    let mut output = BufWriter::new(
        File::create(&cfg.output)
            .with_context(|| format!("creating output {}", cfg.output.display()))?,
    );
    output.write_all(&augment_header(&layout.header))?;

    let mut report = match &cfg.report {
        Some(p) => {
            let mut w = BufWriter::new(File::create(p)?);
            writeln!(w, "#reason\tchrom\tpos\tid\tref\talt")?;
            Some(w)
        }
        None => None,
    };

    let threads = cfg.threads.max(1);
    let batch_size = cfg.batch_size.max(1);
    let capacity = cfg.channel_capacity.max(1);
    let audit_cfg = &cfg.audit;

    let stats = thread::scope(|s| -> anyhow::Result<Stats> {
        let (raw_tx, raw_rx) = bounded::<RawBatch>(capacity);
        let (out_tx, out_rx) = bounded::<OutBatch>(capacity);

        // --- Parser thread ---
        let data_start = layout.data_start;
        s.spawn(move || {
            let mut seq = 0u64;
            let mut batch = Vec::with_capacity(batch_size);
            let mut offset = data_start;
            while let Some((start, end, next)) = next_line(bytes, offset) {
                if let Some(item) = parse_line(bytes, start, end) {
                    batch.push(item);
                    if batch.len() >= batch_size {
                        let full = std::mem::replace(&mut batch, Vec::with_capacity(batch_size));
                        if raw_tx.send(RawBatch { seq, items: full }).is_err() {
                            return;
                        }
                        seq += 1;
                    }
                }
                offset = next;
            }
            if !batch.is_empty() {
                let _ = raw_tx.send(RawBatch { seq, items: batch });
            }
        });

        // --- Worker pool ---
        for _ in 0..threads {
            let raw_rx = raw_rx.clone();
            let out_tx = out_tx.clone();
            let chain = &chain;
            let target_ref = &target_ref;
            let source_ref = &source_ref;
            s.spawn(move || {
                for batch in raw_rx.iter() {
                    let mut lines = Vec::new();
                    for item in batch.items {
                        process_record(
                            item, bytes, chain, target_ref, source_ref, audit_cfg, &mut lines,
                        );
                    }
                    if out_tx
                        .send(OutBatch {
                            seq: batch.seq,
                            lines,
                        })
                        .is_err()
                    {
                        break;
                    }
                }
            });
        }
        drop(raw_rx);
        drop(out_tx);

        // --- Writer (this thread): restore input order ---
        let mut stats = Stats::default();
        let mut pending: HashMap<u64, Vec<OutLine>> = HashMap::new();
        let mut next_seq = 0u64;
        for batch in out_rx.iter() {
            pending.insert(batch.seq, batch.lines);
            while let Some(lines) = pending.remove(&next_seq) {
                for line in lines {
                    match line {
                        OutLine::Lifted(b) => {
                            output.write_all(&b)?;
                            stats.lifted += 1;
                        }
                        OutLine::Rejected(b) => {
                            if let Some(r) = report.as_mut() {
                                r.write_all(&b)?;
                            }
                            stats.rejected += 1;
                        }
                    }
                }
                next_seq += 1;
            }
        }
        Ok(stats)
    })?;

    output.flush()?;
    if let Some(r) = report.as_mut() {
        r.flush()?;
    }
    Ok(stats)
}

/// Runs one parsed record through decompose → normalize → lift → audit, pushing
/// one formatted [`OutLine`] per resulting bi-allelic record.
fn process_record(
    item: RawItem,
    buffer: &[u8],
    chain: &ChainMachine,
    target_ref: &InMemoryReference,
    source_ref: &InMemoryReference,
    audit_cfg: &AuditConfig,
    out: &mut Vec<OutLine>,
) {
    for d in decompose(&item.record, buffer) {
        let is_decomposed = d.is_decomposed();
        let normalized = d.record.into_normalized(buffer, source_ref, is_decomposed);

        // Source interval in 0-based half-open coordinates for the chain lift.
        let chrom = normalized.chrom().resolve(buffer).to_vec();
        let ref_len = normalized.ref_allele().resolve(buffer).len() as u64;
        let pos0 = normalized.pos().saturating_sub(1);
        let end0 = pos0 + ref_len.max(1);
        let chrom_str = String::from_utf8_lossy(&chrom).into_owned();

        let lift: LiftResult = chain.lift_interval(&chrom_str, pos0, end0);
        let audited = audit(normalized, &lift, target_ref, audit_cfg, buffer);

        if audited.audit().is_lifted() {
            out.push(OutLine::Lifted(build_vcf_line(
                &audited,
                &item.filter,
                buffer,
            )));
        } else {
            out.push(OutLine::Rejected(build_reject_line(&audited, buffer)));
        }
    }
}

/// Reconstructs a VCF data line from an audited (target-oriented) record.
fn build_vcf_line(a: &VariantRecord<Audited>, filter: &Bytes, buffer: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(64);
    let push = |out: &mut Vec<u8>, field: &[u8]| out.extend_from_slice(field);

    push(&mut out, a.chrom().resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(a.pos().to_string().as_bytes());
    out.push(b'\t');
    push(&mut out, a.id().resolve(buffer));
    out.push(b'\t');
    push(&mut out, a.ref_allele().resolve(buffer));
    out.push(b'\t');
    push(&mut out, a.alt_allele().resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(fmt_qual(a.qual()).as_bytes());
    out.push(b'\t');
    push(&mut out, filter.resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(&info_with_flags(a.info().resolve(buffer), a));

    let format = a.format().resolve(buffer);
    if !format.is_empty() {
        out.push(b'\t');
        push(&mut out, format);
        let samples = a.samples().resolve(buffer);
        if !samples.is_empty() {
            out.push(b'\t');
            push(&mut out, samples);
        }
    }
    out.push(b'\n');
    out
}

/// Formats a rejected record for the report (`reason\tchrom\tpos\tid\tref\talt`).
/// Rejected records keep their *source* coordinates.
fn build_reject_line(a: &VariantRecord<Audited>, buffer: &[u8]) -> Vec<u8> {
    let reason = a
        .audit()
        .rejected
        .map(|r| r.tag())
        .unwrap_or("CannotLiftOver");
    let mut out = Vec::with_capacity(48);
    out.extend_from_slice(reason.as_bytes());
    out.push(b'\t');
    out.extend_from_slice(a.chrom().resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(a.pos().to_string().as_bytes());
    out.push(b'\t');
    out.extend_from_slice(a.id().resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(a.ref_allele().resolve(buffer));
    out.push(b'\t');
    out.extend_from_slice(a.alt_allele().resolve(buffer));
    out.push(b'\n');
    out
}

/// Appends the auditor's flag tags (SwappedAlleles, …) to an INFO field.
fn info_with_flags(info: &[u8], a: &VariantRecord<Audited>) -> Vec<u8> {
    let flags = &a.audit().flags;
    if flags.is_empty() {
        return info.to_vec();
    }
    let tags = flags.iter().map(|r| r.tag()).collect::<Vec<_>>().join(";");
    if info == b"." || info.is_empty() {
        tags.into_bytes()
    } else {
        let mut out = info.to_vec();
        out.push(b';');
        out.extend_from_slice(tags.as_bytes());
        out
    }
}

/// Formats QUAL, preserving `.` for missing and trimming integer-valued floats.
fn fmt_qual(qual: Option<f64>) -> String {
    match qual {
        None => ".".to_string(),
        Some(x) if x.fract() == 0.0 => format!("{}", x as i64),
        Some(x) => {
            let mut s = format!("{x:.4}");
            while s.ends_with('0') {
                s.pop();
            }
            s
        }
    }
}

/// Inserts `##INFO` header lines for the flags the auditor may add, immediately
/// before the `#CHROM` column-header line.
fn augment_header(header: &[u8]) -> Vec<u8> {
    const META: &[u8] = b"\
##INFO=<ID=SwappedAlleles,Number=0,Type=Flag,Description=\"REF and ALT swapped during liftover\">\n\
##INFO=<ID=ReverseComplementedAlleles,Number=0,Type=Flag,Description=\"Alleles reverse-complemented (strand inversion)\">\n\
##INFO=<ID=RealignedAnchor,Number=0,Type=Flag,Description=\"Indel anchor recovered by Needleman-Wunsch realignment\">\n";

    // Find the #CHROM line and insert META just before it.
    if let Some(pos) = find_subslice(header, b"\n#CHROM") {
        let mut out = Vec::with_capacity(header.len() + META.len());
        out.extend_from_slice(&header[..=pos]); // include the '\n'
        out.extend_from_slice(META);
        out.extend_from_slice(&header[pos + 1..]);
        out
    } else if header.starts_with(b"#CHROM") {
        let mut out = Vec::with_capacity(header.len() + META.len());
        out.extend_from_slice(META);
        out.extend_from_slice(header);
        out
    } else {
        header.to_vec()
    }
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|w| w == needle)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fmt_qual_variants() {
        assert_eq!(fmt_qual(None), ".");
        assert_eq!(fmt_qual(Some(50.0)), "50");
        assert_eq!(fmt_qual(Some(29.5)), "29.5");
    }

    #[test]
    fn augment_header_inserts_before_chrom() {
        let h = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\n";
        let out = augment_header(h);
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("##INFO=<ID=SwappedAlleles"));
        // META comes before the column header.
        assert!(s.find("SwappedAlleles").unwrap() < s.find("#CHROM").unwrap());
    }
}
