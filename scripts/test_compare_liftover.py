#!/usr/bin/env python3
"""Self-test for compare_liftover.py's classification and acceptance gate.

Uses tiny SYNTHETIC variants (not real genomic data and not benchmark numbers) —
its only job is to prove the diff/gate logic is correct before the harness is
run for real against bcftools. Run with:  python scripts/test_compare_liftover.py
"""

import sys

import compare_liftover as C


def V(chrom, pos, ref, alt):
    return C.Variant(chrom, pos, ref, alt)


def test_classification():
    ma = {("chr1", 50)}
    assert C.classify(V("chr1", 10, "A", "G"), ma) == "snv"
    assert C.classify(V("chr1", 20, "AT", "A"), ma) == "indel"  # unique deletion
    assert C.classify(V("chr1", 30, "A", "ATAT"), ma) == "str"  # AT-repeat insertion
    assert C.classify(V("chr1", 40, "ATAT", "A"), ma) == "str"  # AT-repeat deletion
    assert C.classify(V("chr1", 50, "A", "G"), ma) == "multiallelic"  # site flagged
    assert C.classify(V("chr1", 60, "AC", "GT"), ma) == "other"  # equal-length MNV
    print("ok: classification")


def test_is_repeat():
    assert C.is_repeat("ATAT")
    assert C.is_repeat("AAA")
    assert C.is_repeat("CACACA")
    assert not C.is_repeat("ATG")
    assert not C.is_repeat("A")
    print("ok: is_repeat")


def test_multiallelic_detection():
    inp = [V("chr1", 5, "A", "G"), V("chr1", 5, "A", "T"), V("chr1", 9, "C", "T")]
    ma = C.multiallelic_sites_of(inp)
    assert ma == {("chr1", 5)}
    print("ok: multiallelic detection")


def test_gate_passes_when_we_drop_no_more_indels():
    # 4 indels in input; bcftools drops 2, we drop 1 -> our rate lower -> PASS.
    inp = [V("c", i, "AT", "A") for i in range(1, 5)]
    ours_drop = [V("c", 1, "AT", "A")]
    bt_drop = [V("c", 1, "AT", "A"), V("c", 2, "AT", "A")]
    r = C.compare(inp, ours_drop, bt_drop)
    assert r.gate_passed, r.gate_detail
    assert r.per_class["indel"].total == 4
    assert r.per_class["indel"].ours_dropped == 1
    assert r.per_class["indel"].bcftools_dropped == 2
    print("ok: gate passes when our indel drop rate is lower")


def test_gate_fails_when_we_drop_more_indels():
    inp = [V("c", i, "AT", "A") for i in range(1, 5)]
    ours_drop = [V("c", 1, "AT", "A"), V("c", 2, "AT", "A"), V("c", 3, "AT", "A")]
    bt_drop = [V("c", 1, "AT", "A")]
    r = C.compare(inp, ours_drop, bt_drop)
    assert not r.gate_passed, r.gate_detail
    print("ok: gate fails when our indel drop rate is higher")


def test_gate_ties_pass():
    # Equal drop rates must PASS (gate is "must not exceed").
    inp = [V("c", i, "AT", "A") for i in range(1, 5)]
    drop = [V("c", 1, "AT", "A")]
    r = C.compare(inp, drop, list(drop))
    assert r.gate_passed
    assert r.both_dropped == 1 and r.ours_only_dropped == 0
    print("ok: equal drop rates pass, Venn intersects")


def test_str_counts_toward_gate():
    # An STR deletion we drop but bcftools keeps must FAIL the gate (STR ⊂ indel).
    inp = [V("c", 1, "ATAT", "A")]
    r = C.compare(inp, ours_dropped=list(inp), bcftools_dropped=[])
    assert r.per_class["str"].total == 1
    assert not r.gate_passed
    print("ok: STR counts toward the indel gate")


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
    print(f"\nAll {len(tests)} self-tests passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
