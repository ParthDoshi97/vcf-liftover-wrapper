# vcf-liftover-wrapper

High-throughput clinical VCF coordinate liftover engine (GRCh37 ⇄ GRCh38 via
UCSC chain files), in Rust.

## Status: Phase 1 complete (typestate scaffold)

Phases 2–6 are **not started** — blocked by the offline environment (no registry
access; the mandated `chainfile` / `coitrees` / `noodles-*` / `proptest` crates
are not cached). See [BLOCKERS.md](BLOCKERS.md) for details and unblock options.

Everything below the scaffold line is designed but not yet implemented.

## Workspace layout

```
Cargo.toml                         # workspace
crates/
  vlw-core/                        # library — logic, unit-testable w/o IO
    src/byte_span.rs   ✅ ByteSpan + Bytes (zero-copy field model)
    src/reason.rs      ✅ ReasonCode taxonomy (Picard-mirrored)
    src/typestate.rs   ✅ VariantRecord<State> + consuming transitions
    src/lib.rs         ✅ crate root / re-exports
    src/normalizer.rs  ⛔ Phase 3 (decomposition + left-alignment)
    src/liftover.rs    ⛔ Phase 2 (chain projection; needs chainfile/coitrees)
    src/auditor.rs     ⛔ Phase 4 (FASTA cross-check; needs noodles-fasta)
  vcf-liftover-wrapper/            # binary — CLI + streaming pipeline
    src/main.rs        ✅ clap arg surface (Phase 5 flags declared)
                       ⛔ Phase 5 pipeline (mmap → workers → writer) not wired
```

## What Phase 1 delivers (verified green offline)

- `cargo build`, `cargo test` (**9 passing**), `cargo clippy -- -D warnings`,
  and `cargo fmt --check` all clean.
- **`ByteSpan` / `Bytes`** — zero-copy offsets into the shared mmap buffer, with
  an owned escape hatch for the allele rewrites the normalizer/auditor need.
- **Typestate pipeline** — `Raw → Normalized → Mapped → Audited` as four sealed
  marker types. Transitions (`into_normalized`/`into_mapped`/`into_audited`)
  **consume `self`**, and record fields are private with `new_raw` as the only
  public constructor, so "no stage may be skipped" and "no stale-state reuse"
  are compile-time guarantees, not runtime checks.
- **`ReasonCode`** — machine-readable rejection/rewrite taxonomy mirroring
  Picard FILTER values, partitioned into rejections vs. emitted-with-flag.
- CI workflow (`.github/workflows/ci.yml`) running fmt/clippy/test.

## Remaining work (per the build prompt)

| Phase | Module            | Key dependency        |
|-------|-------------------|-----------------------|
| 2     | `liftover.rs`     | `chainfile`, `coitrees` |
| 3     | `normalizer.rs`   | (pure Rust)           |
| 4     | `auditor.rs`      | `noodles-fasta`       |
| 5     | pipeline + CLI    | `crossbeam-channel` (cached), `memmap2` (cached), `noodles-vcf/bgzf/tabix` |
| 6     | validation harness| bcftools +liftover; 1000G data |

Test fixtures and the crates must be sourced (not fabricated) — URLs are in
[BLOCKERS.md](BLOCKERS.md).

## Build

```sh
cargo build
cargo test
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```
