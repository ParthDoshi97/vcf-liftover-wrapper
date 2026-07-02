//! `vcf-liftover-wrapper` CLI entry point.
//!
//! Phase 1 scaffold: the argument surface from Phase 5 is declared here so the
//! CLI shape is fixed early, but the streaming pipeline (mmap → normalizer →
//! liftover → auditor → writer) is not wired yet. Running the binary today
//! prints the resolved configuration and exits, making clear the engine is not
//! implemented rather than silently doing nothing.

use clap::Parser;

/// High-throughput clinical VCF coordinate liftover (GRCh37 ⇄ GRCh38 via UCSC
/// chain files).
#[derive(Debug, Parser)]
#[command(name = "vcf-liftover-wrapper", version, about)]
struct Cli {
    /// UCSC chain file (`.chain` or `.chain.gz`) describing source→target blocks.
    #[arg(long)]
    chain: std::path::PathBuf,

    /// Input VCF (`.vcf` or `.vcf.gz`).
    #[arg(long)]
    input: std::path::PathBuf,

    /// Output (lifted) VCF path.
    #[arg(long)]
    output: std::path::PathBuf,

    /// Target-assembly FASTA (indexed, `.fai`) for the audit cross-check.
    #[arg(long)]
    target_fasta: std::path::PathBuf,

    /// Optional source-assembly FASTA for pre-lift sanity checks.
    #[arg(long)]
    source_fasta: Option<std::path::PathBuf>,

    /// Rejected-variants report (VCF or TSV) — every non-lifted record with its
    /// reason code, so nothing is silently lost.
    #[arg(long)]
    report: Option<std::path::PathBuf>,

    /// Worker thread count (default: detected CPU count in Phase 5).
    #[arg(long)]
    threads: Option<usize>,

    /// Records per batch on the pipeline channels.
    #[arg(long, default_value_t = 10_000)]
    batch_size: usize,

    /// Bounded channel depth (backpressure).
    #[arg(long, default_value_t = 64)]
    channel_capacity: usize,

    /// ±window (bp) for Needleman-Wunsch anchor realignment.
    #[arg(long, default_value_t = 50)]
    realign_window: usize,

    /// Disable REF/ALT swap handling (for ClinVar-style databases where a swap
    /// must not be applied). Mirrors transanno's flag.
    #[arg(long)]
    no_swap: bool,
}

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();
    // Phase 1: the engine is not wired yet. Be explicit about it — do not exit 0
    // pretending work was done.
    eprintln!("vcf-liftover-wrapper: configuration parsed:\n{cli:#?}");
    anyhow::bail!(
        "liftover engine not yet implemented (Phase 1 scaffold only); \
         pipeline lands in Phase 5 once mandated crates are available"
    );
}
