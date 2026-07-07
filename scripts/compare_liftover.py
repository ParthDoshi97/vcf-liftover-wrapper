#!/usr/bin/env python3
"""Compare vcf-liftover-wrapper against bcftools +liftover on the same input.

This is the Phase 6 acceptance harness. It is intentionally *not* part of the
Rust crate: it runs the two tools' real outputs and diffs them. It never
invents numbers — every count below is derived from the files you pass in.

Given the original input VCF and, for each tool, its lifted-output VCF plus its
rejected-variants file, this script:

  * classifies every source variant as snv / indel / str / multiallelic,
  * counts, per class, how many each tool dropped (from the reject files),
  * reports drop rates and a drop-set Venn (both / only-ours / only-bcftools),
  * and ENFORCES the acceptance gate: our indel (incl. STR) drop rate must not
    exceed bcftools/liftover's. Exit code is non-zero if the gate fails.

Matching caveat: the drop-set Venn keys variants by (chrom, pos, REF, ALT) as
written by each tool. Because both tools left-align/normalize, equivalent
variants can be written differently; the Venn is therefore informational. The
drop-RATE gate is count-based and does not depend on cross-tool key matching —
that is the authoritative metric.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from collections import defaultdict
from dataclasses import dataclass, field


def _open(path: str):
    """Opens a text file, transparently decompressing `.gz`."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


CLASSES = ["snv", "indel", "str", "multiallelic", "other"]
# Length-changing classes used for the acceptance gate ("indels").
GATE_CLASSES = {"indel", "str"}


@dataclass
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str

    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref.upper(), self.alt.upper())


def parse_vcf(path: str) -> list[Variant]:
    """Parses a VCF, splitting multi-allelic ALTs into one Variant each."""
    out: list[Variant] = []
    with _open(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            chrom, pos, ref = f[0], int(f[1]), f[3]
            for alt in f[4].split(","):
                out.append(Variant(chrom, pos, ref, alt))
    return out


def parse_reject_tsv(path: str) -> list[Variant]:
    """Parses our reject report: `reason\tchrom\tpos\tid\tref\talt`."""
    out: list[Variant] = []
    with _open(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            # reason, chrom, pos, id, ref, alt
            for alt in f[5].split(","):
                out.append(Variant(f[1], int(f[2]), f[4], alt))
    return out


def is_repeat(seq: str) -> bool:
    """True if `seq` (len >= 2) is a whole number of repeats of a shorter unit."""
    n = len(seq)
    if n < 2:
        return False
    for p in range(1, n // 2 + 1):
        if n % p == 0 and seq == seq[:p] * (n // p):
            return True
    return False


def is_str_indel(ref: str, alt: str) -> bool:
    """Heuristic STR test for a length-changing variant.

    Uses the *longer* allele's periodicity rather than the trimmed indel diff:
    the anchor base is part of the repeat, so trimming it destroys the period
    (e.g. `ATAT`->`A` deletes `TAT`, which is not periodic, yet the locus is an
    AT repeat). Reference-free, so this is an approximation — documented in the
    harness README.
    """
    longer = ref if len(ref) >= len(alt) else alt
    return is_repeat(longer)


def classify(v: Variant, multiallelic_sites: set[tuple[str, int]]) -> str:
    """Assigns one mutually-exclusive class (multiallelic takes precedence)."""
    if (v.chrom, v.pos) in multiallelic_sites:
        return "multiallelic"
    if len(v.ref) == 1 and len(v.alt) == 1:
        return "snv"
    if len(v.ref) != len(v.alt):
        return "str" if is_str_indel(v.ref, v.alt) else "indel"
    return "other"  # equal-length MNV


def multiallelic_sites_of(input_variants: list[Variant]) -> set[tuple[str, int]]:
    counts: dict[tuple[str, int], int] = defaultdict(int)
    for v in input_variants:
        counts[(v.chrom, v.pos)] += 1
    return {site for site, n in counts.items() if n > 1}


@dataclass
class ClassCounts:
    total: int = 0
    ours_dropped: int = 0
    bcftools_dropped: int = 0

    def ours_rate(self) -> float:
        return self.ours_dropped / self.total if self.total else 0.0

    def bcftools_rate(self) -> float:
        return self.bcftools_dropped / self.total if self.total else 0.0


@dataclass
class Report:
    per_class: dict[str, ClassCounts] = field(default_factory=dict)
    both_dropped: int = 0
    ours_only_dropped: int = 0
    bcftools_only_dropped: int = 0
    gate_passed: bool = True
    gate_detail: str = ""


def compare(
    input_variants: list[Variant],
    ours_dropped: list[Variant],
    bcftools_dropped: list[Variant],
) -> Report:
    ma = multiallelic_sites_of(input_variants)
    per_class = {c: ClassCounts() for c in CLASSES}

    for v in input_variants:
        per_class[classify(v, ma)].total += 1
    for v in ours_dropped:
        per_class[classify(v, ma)].ours_dropped += 1
    for v in bcftools_dropped:
        per_class[classify(v, ma)].bcftools_dropped += 1

    # Drop-set Venn (informational; keyed by written representation).
    ours_keys = {v.key() for v in ours_dropped}
    bt_keys = {v.key() for v in bcftools_dropped}
    report = Report(per_class=per_class)
    report.both_dropped = len(ours_keys & bt_keys)
    report.ours_only_dropped = len(ours_keys - bt_keys)
    report.bcftools_only_dropped = len(bt_keys - ours_keys)

    # Acceptance gate: our length-changing (indel + STR) drop rate must not
    # exceed bcftools/liftover's on this dataset.
    gate_total = sum(per_class[c].total for c in GATE_CLASSES)
    ours_gate = sum(per_class[c].ours_dropped for c in GATE_CLASSES)
    bt_gate = sum(per_class[c].bcftools_dropped for c in GATE_CLASSES)
    ours_rate = ours_gate / gate_total if gate_total else 0.0
    bt_rate = bt_gate / gate_total if gate_total else 0.0
    report.gate_passed = ours_rate <= bt_rate
    report.gate_detail = (
        f"indel(+STR) drop rate: ours {ours_gate}/{gate_total} = {ours_rate:.4f}, "
        f"bcftools {bt_gate}/{gate_total} = {bt_rate:.4f}"
    )
    return report


def format_report(report: Report) -> str:
    lines = []
    lines.append("=" * 68)
    lines.append("vcf-liftover-wrapper  vs  bcftools +liftover")
    lines.append("=" * 68)
    header = f"{'class':<14}{'input':>8}{'ours drop':>12}{'bt drop':>10}{'ours %':>9}{'bt %':>9}"
    lines.append(header)
    lines.append("-" * len(header))
    for c in CLASSES:
        cc = report.per_class[c]
        if cc.total == 0 and cc.ours_dropped == 0 and cc.bcftools_dropped == 0:
            continue
        lines.append(
            f"{c:<14}{cc.total:>8}{cc.ours_dropped:>12}{cc.bcftools_dropped:>10}"
            f"{cc.ours_rate() * 100:>8.2f}%{cc.bcftools_rate() * 100:>8.2f}%"
        )
    lines.append("-" * len(header))
    lines.append(
        f"drop-set Venn: both={report.both_dropped}  "
        f"only-ours={report.ours_only_dropped}  "
        f"only-bcftools={report.bcftools_only_dropped}"
    )
    lines.append(report.gate_detail)
    lines.append("")
    lines.append(f"ACCEPTANCE GATE: {'PASS' if report.gate_passed else 'FAIL'}")
    lines.append("=" * 68)
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True, help="original source VCF")
    ap.add_argument("--ours-out", required=True, help="our lifted output VCF")
    ap.add_argument("--ours-reject", required=True, help="our reject TSV report")
    ap.add_argument("--bcftools-out", required=True, help="bcftools lifted output VCF")
    ap.add_argument("--bcftools-reject", required=True, help="bcftools reject VCF")
    args = ap.parse_args(argv)

    input_variants = parse_vcf(args.input)
    ours_dropped = parse_reject_tsv(args.ours_reject)
    bcftools_dropped = parse_vcf(args.bcftools_reject)

    report = compare(input_variants, ours_dropped, bcftools_dropped)
    print(format_report(report))
    return 0 if report.gate_passed else 1


if __name__ == "__main__":
    sys.exit(main())
