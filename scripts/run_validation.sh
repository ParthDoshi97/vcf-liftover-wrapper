#!/usr/bin/env bash
#
# Phase 6 acceptance harness: runs vcf-liftover-wrapper AND bcftools +liftover on
# the same input, then diffs their drops and enforces the acceptance gate (our
# indel drop rate must not exceed bcftools/liftover's).
#
# This runs the tools for real. It fabricates nothing — the summary at the end
# is computed entirely from the two tools' actual output/reject files.
#
# Inputs (override via environment):
#   CHAIN, INPUT_VCF, SRC_FA, DST_FA   (defaults under scripts/data)
#   DATA_DIR, WORK_DIR
#
# Prerequisites:
#   - bcftools with the +liftover plugin (Genovese et al. — github.com/freeseek/score)
#   - python 3
#   - a Rust toolchain (the release binary is built if missing)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
DATA_DIR="${DATA_DIR:-$SCRIPT_DIR/data}"
WORK_DIR="${WORK_DIR:-$SCRIPT_DIR/work}"

CHAIN="${CHAIN:-$DATA_DIR/hg19ToHg38.over.chain.gz}"
INPUT_VCF="${INPUT_VCF:-$DATA_DIR/input.vcf.gz}"
SRC_FA="${SRC_FA:-$DATA_DIR/hg19.chr21.fa}"
DST_FA="${DST_FA:-$DATA_DIR/hg38.chr21.fa}"

die() { echo "ERROR: $*" >&2; exit 2; }

# --- Prerequisites -----------------------------------------------------------
command -v bcftools >/dev/null 2>&1 \
  || die "bcftools not found. Install it with the +liftover plugin (freeseek/score)."
bcftools +liftover --version >/dev/null 2>&1 \
  || die "bcftools is present but the +liftover plugin is not installed (set BCFTOOLS_PLUGINS)."
PY="$(command -v python3 || command -v python)" || die "python not found."
command -v cargo >/dev/null 2>&1 || die "cargo (Rust toolchain) not found."

for f in "$CHAIN" "$INPUT_VCF" "$SRC_FA" "$DST_FA"; do
  [[ -f "$f" ]] || die "missing input: $f  (run scripts/fetch_data.sh, or set env vars)"
done

mkdir -p "$WORK_DIR"
BIN="$REPO_DIR/target/release/vcf-liftover-wrapper"

echo ">> Building release binary..."
( cd "$REPO_DIR" && cargo build --release -q )

OURS_OUT="$WORK_DIR/ours.vcf"
OURS_REJECT="$WORK_DIR/ours.reject.tsv"
BT_OUT="$WORK_DIR/bcftools.vcf"
BT_REJECT="$WORK_DIR/bcftools.reject.vcf"

echo ">> Running vcf-liftover-wrapper..."
"$BIN" \
  --chain "$CHAIN" \
  --input "$INPUT_VCF" \
  --output "$OURS_OUT" \
  --target-fasta "$DST_FA" \
  --source-fasta "$SRC_FA" \
  --report "$OURS_REJECT"

echo ">> Running bcftools +liftover..."
# Flag names follow the Genovese +liftover plugin; adjust for your plugin build.
bcftools +liftover --no-version -Ov "$INPUT_VCF" -- \
  -s "$SRC_FA" \
  -f "$DST_FA" \
  -c "$CHAIN" \
  --reject "$BT_REJECT" \
  --reject-type v \
  > "$BT_OUT"

echo ">> Comparing outputs..."
set +e
"$PY" "$SCRIPT_DIR/compare_liftover.py" \
  --input "$INPUT_VCF" \
  --ours-out "$OURS_OUT" \
  --ours-reject "$OURS_REJECT" \
  --bcftools-out "$BT_OUT" \
  --bcftools-reject "$BT_REJECT"
GATE=$?
set -e

if [[ $GATE -eq 0 ]]; then
  echo ">> Acceptance gate PASSED."
else
  echo ">> Acceptance gate FAILED (our indel drop rate exceeds bcftools/liftover's)." >&2
fi
exit $GATE
