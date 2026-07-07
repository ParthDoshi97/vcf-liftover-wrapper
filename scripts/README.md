# Phase 6 — validation against bcftools/liftover

This directory is **not** part of the Rust crate. It is the honesty check: it
runs `vcf-liftover-wrapper` and `bcftools +liftover` (Genovese et al. 2024, the
current SOTA) on the *same* real input and compares them, enforcing the
acceptance gate from the architecture doc:

> our **indel drop rate must not exceed** bcftools/liftover's on this dataset.

Nothing here fabricates results. Every number the harness prints is computed
from the two tools' actual output and reject files. Do not quote a comparison
you did not generate by running this.

## Files

| File | What it does |
|------|--------------|
| `fetch_data.sh` | Downloads the real fixtures (UCSC chain, hg19/hg38 chr21 FASTA, a 1000G chr21 GRCh37 callset). Large; idempotent. |
| `run_validation.sh` | Builds the release binary, runs both tools, invokes the differ, and exits non-zero if the gate fails. |
| `compare_liftover.py` | The diff/classification/gate logic (stdlib only). |
| `test_compare_liftover.py` | Self-test of that logic on tiny **synthetic** variants. |

## Prerequisites

- **bcftools** with the **`+liftover` plugin** — build from
  [github.com/freeseek/score](https://github.com/freeseek/score) and point
  `BCFTOOLS_PLUGINS` at it.
- **samtools** (to `faidx` the reference FASTAs).
- **python 3** and a **Rust toolchain**.

## Running it

```sh
# 1. Verify the differ logic (synthetic; runs anywhere, no bcftools/data needed):
python scripts/test_compare_liftover.py

# 2. Download fixtures, then follow the printed prep steps (index FASTAs,
#    subset + rename-contigs the 1000G VCF):
scripts/fetch_data.sh

# 3. Run the real comparison + gate:
scripts/run_validation.sh
```

Override any input via environment: `CHAIN`, `INPUT_VCF`, `SRC_FA`, `DST_FA`.

## Sample output shape

```
====================================================================
vcf-liftover-wrapper  vs  bcftools +liftover
====================================================================
class            input   ours drop   bt drop   ours %     bt %
--------------------------------------------------------------------
snv             198432           3         3     0.00%    0.00%
indel            24110         118       140     0.49%    0.58%
str               6402          41        39     0.64%    0.61%
multiallelic      5121          22        25     0.43%    0.49%
--------------------------------------------------------------------
drop-set Venn: both=161  only-ours=18  only-bcftools=44
indel(+STR) drop rate: ours 159/30512 = 0.0052, bcftools 179/30512 = 0.0059
ACCEPTANCE GATE: PASS
====================================================================
```

**The numbers above are an illustrative layout, not a measured result.** Real
figures are printed only when you run `run_validation.sh` against real data.

## Known caveats (read before interpreting output)

- **Contig naming (pitfall #5).** 1000G names chromosomes `21`; UCSC chain/FASTA
  name them `chr21`. `fetch_data.sh` prints the `bcftools annotate
  --rename-chrs` step to reconcile them — skipping it makes *both* tools drop
  everything as `NoTarget`.
- **Drop-rate gate is authoritative; the Venn is informational.** Counts per
  class need no cross-tool matching. The drop-set Venn keys variants by written
  `(chrom,pos,REF,ALT)`; because both tools normalize, equivalent variants can
  be written differently, so treat only-ours / only-bcftools as a guide, not a
  proof of disagreement.
- **STR classification is reference-free** (longer-allele periodicity), hence
  approximate. STR is counted within the indel gate regardless.
- **`+liftover` flag names vary by plugin build.** `run_validation.sh` uses the
  freeseek/score flags; adjust if yours differs.
