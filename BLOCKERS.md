# Environment blockers (read before Phase 2)

**Status as of 2026-07-01.** Phase 1 (typestate scaffold) is complete and builds
offline. Phases 2–6 are blocked on the two issues below.

## 1. Network to the crate registry is down

`crates.io` (index) and `github.com` both time out from this machine:

```
curl https://index.crates.io/config.json  -> timeout
curl https://github.com                    -> timeout (revocation server offline)
```

`cargo build --offline` works only against the local registry cache.

## 2. The mandated genomics crates are NOT in the local cache

The build prompt explicitly forbids hand-rolling chain parsing, interval
indexing, and VCF/FASTA I/O, requiring these crates. None are cached, and none
can be fetched right now:

| Crate                         | Needed by         | Cached? |
|-------------------------------|-------------------|---------|
| `chainfile`                   | liftover (P2)     | ❌ no   |
| `coitrees` / `rust-lapper`    | liftover (P2)     | ❌ no   |
| `noodles-vcf`                 | I/O (P5)          | ❌ no   |
| `noodles-fasta`               | auditor (P4)      | ❌ no   |
| `noodles-bgzf`                | I/O (P5)          | ❌ no   |
| `noodles-tabix`               | I/O (P5)          | ❌ no   |
| `proptest`                    | property tests    | ❌ no   |
| `criterion`                   | benchmarks        | ✅ yes  |

Cached and usable: `thiserror`, `anyhow`, `clap`, `crossbeam-channel`,
`memmap2`, `rand`, `rayon`, `serde`, `bstr`, `tempfile`, `assert_cmd`,
`flate2`, `zstd`, `criterion`.

## 3. Test fixtures require download too

Phases 2/4/6 need a real GRCh37→GRCh38 chr21 chain file and matched FASTA
slices. Per the build prompt these must **not** be fabricated. Sources once
network is restored:

- Chain: `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz`
- FASTA (GRCh38 chr21): `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz`
- FASTA (GRCh37 chr21): `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr21.fa.gz`
- BCFtools/liftover (Phase 6 baseline): `https://github.com/freeseek/score`

## Unblock options

1. **Restore network** (or a crates.io mirror / proxy), then `cargo fetch`.
2. **Vendor** the crates: run `cargo vendor` on a connected machine and drop the
   `vendor/` dir + `.cargo/config.toml` here.
3. Proceed only where cached crates suffice (the typestate/coordinate-math layer
   can be written and unit-tested; anything touching chain/FASTA/VCF I/O cannot).
