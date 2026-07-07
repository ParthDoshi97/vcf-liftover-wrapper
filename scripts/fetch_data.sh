#!/usr/bin/env bash
#
# Downloads the real fixtures for the Phase 6 validation harness:
#   - GRCh37 -> GRCh38 UCSC liftover chain
#   - GRCh37 (hg19) and GRCh38 (hg38) chr21 reference FASTAs
#   - a 1000 Genomes phase-3 chr21 callset (GRCh37)
#
# Nothing here is fabricated: these are the canonical public sources. Files are
# large; everything is skipped if already present. Set DATA_DIR to relocate.
#
# NOTE ON CONTIG NAMING (this is pitfall #5, and it bites here):
#   The 1000G phase-3 VCF names chromosomes "21"; UCSC chain+FASTA name them
#   "chr21". You MUST reconcile these before lifting, e.g. add the "chr" prefix
#   to the VCF (bcftools annotate --rename-chrs) OR use an Ensembl/GRCh-named
#   chain+FASTA. run_validation.sh does not guess for you.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-$SCRIPT_DIR/data}"
mkdir -p "$DATA_DIR"

CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
HG19_CHR21_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr21.fa.gz"
HG38_CHR21_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz"
G1K_CHR21_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr21.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

fetch() { # url dest
  local url="$1" dest="$2"
  if [[ -f "$dest" ]]; then
    echo "  [skip] $dest already present"
  else
    echo "  [get ] $url"
    curl -fL --retry 3 -o "$dest" "$url"
  fi
}

echo "Downloading fixtures into $DATA_DIR ..."
fetch "$CHAIN_URL"      "$DATA_DIR/hg19ToHg38.over.chain.gz"
fetch "$HG19_CHR21_URL" "$DATA_DIR/hg19.chr21.fa.gz"
fetch "$HG38_CHR21_URL" "$DATA_DIR/hg38.chr21.fa.gz"
fetch "$G1K_CHR21_URL"  "$DATA_DIR/1kg.chr21.vcf.gz"

cat <<EOF

Downloaded. Remaining prep (needs samtools/bcftools; done once):

  # 1. Decompress + index the reference FASTAs (bcftools/faidx need a .fai)
  gunzip -kf "$DATA_DIR/hg19.chr21.fa.gz" "$DATA_DIR/hg38.chr21.fa.gz"
  samtools faidx "$DATA_DIR/hg19.chr21.fa"
  samtools faidx "$DATA_DIR/hg38.chr21.fa"

  # 2. Subset the 1000G callset (the full file is large) and rename contigs
  #    from "21" to "chr21" to match the UCSC chain/FASTA (pitfall #5):
  echo "21 chr21" > "$DATA_DIR/rename.txt"
  bcftools view "$DATA_DIR/1kg.chr21.vcf.gz" 21:1-5000000 \\
    | bcftools annotate --rename-chrs "$DATA_DIR/rename.txt" -Oz \\
      -o "$DATA_DIR/input.vcf.gz"
  bcftools index -t "$DATA_DIR/input.vcf.gz"

Then run:  scripts/run_validation.sh
EOF
