//! `vcf-liftover-wrapper` CLI entry point (thin wrapper over the library crate).

use clap::Parser;
use vcf_liftover_wrapper::pipeline::{self, RunConfig};
use vlw_core::AuditConfig;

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

    /// Target-assembly FASTA for the audit cross-check.
    #[arg(long)]
    target_fasta: std::path::PathBuf,

    /// Optional source-assembly FASTA (enables full indel left-alignment).
    #[arg(long)]
    source_fasta: Option<std::path::PathBuf>,

    /// Rejected-variants report (TSV) — every non-lifted record with its reason
    /// code, so nothing is silently lost.
    #[arg(long)]
    report: Option<std::path::PathBuf>,

    /// Worker thread count (default: detected parallelism).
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

    let threads = cli
        .threads
        .or_else(|| std::thread::available_parallelism().ok().map(Into::into))
        .unwrap_or(1);

    let audit = AuditConfig {
        swap_enabled: !cli.no_swap,
        realign_window: cli.realign_window as u64,
        ..AuditConfig::default()
    };

    let cfg = RunConfig {
        chain: cli.chain,
        input: cli.input,
        output: cli.output,
        target_fasta: cli.target_fasta,
        source_fasta: cli.source_fasta,
        report: cli.report,
        threads,
        batch_size: cli.batch_size,
        channel_capacity: cli.channel_capacity,
        audit,
    };

    let stats = pipeline::run(cfg)?;
    eprintln!(
        "vcf-liftover-wrapper: {} lifted, {} rejected",
        stats.lifted, stats.rejected
    );
    Ok(())
}
