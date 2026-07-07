//! End-to-end pipeline test over a **synthetic** (not real-genome) chain +
//! FASTA + VCF, exercising several pitfall categories through the real
//! parser → decompose → normalize → lift → audit → writer path.
//!
//! Scenario: an identity chain maps source contig `src` onto target `tgt` over
//! `[0, 30)`. The target FASTA differs from the source at chosen loci to force a
//! clean lift, a REF/ALT swap, and a no-target rejection; one site is
//! multi-allelic to exercise decomposition.

use std::fs;
use std::path::{Path, PathBuf};

use vcf_liftover_wrapper::pipeline::{run, RunConfig};
use vlw_core::AuditConfig;

fn write(dir: &Path, name: &str, contents: &[u8]) -> PathBuf {
    let p = dir.join(name);
    fs::write(&p, contents).unwrap();
    p
}

fn fasta(name: &str, seq: &[u8]) -> Vec<u8> {
    let mut v = format!(">{name}\n").into_bytes();
    v.extend_from_slice(seq);
    v.push(b'\n');
    v
}

#[test]
fn end_to_end_lift_with_swap_multiallelic_and_reject() {
    let dir = tempfile::tempdir().unwrap();

    // Target reference: 'C' filler, with A/T/A planted at the test loci.
    let mut tgt = vec![b'C'; 30];
    tgt[4] = b'A'; // v1 clean REF=A
    tgt[9] = b'T'; // v2 swap: target == source ALT (T)
    tgt[14] = b'A'; // v4 multiallelic REF=A
                    // Source reference (for normalization; identical at SNV loci).
    let mut src = vec![b'C'; 30];
    src[4] = b'A';
    src[9] = b'C';
    src[14] = b'A';

    let chain = write(
        dir.path(),
        "test.chain",
        b"chain 100 src 30 + 0 30 tgt 30 + 0 30 1\n30\n\n",
    );
    let target_fa = write(dir.path(), "tgt.fa", &fasta("tgt", &tgt));
    let source_fa = write(dir.path(), "src.fa", &fasta("src", &src));

    let vcf = b"\
##fileformat=VCFv4.2\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
src\t5\tv1\tA\tG\t50\tPASS\tAF=0.1\tGT\t0/1\n\
src\t10\tv2\tC\tT\t60\tPASS\tAF=0.25;AC=1;AN=4\tGT\t1/1\n\
other\t3\tv3\tA\tG\t40\tPASS\t.\tGT\t0/1\n\
src\t15\tv4\tA\tG,T\t70\tPASS\t.\tGT\t1/2\n";
    let input = write(dir.path(), "in.vcf", vcf);
    let output = dir.path().join("out.vcf");
    let report = dir.path().join("reject.tsv");

    let cfg = RunConfig {
        chain,
        input,
        output: output.clone(),
        target_fasta: target_fa,
        source_fasta: Some(source_fa),
        report: Some(report.clone()),
        threads: 4,
        batch_size: 2,
        channel_capacity: 8,
        audit: AuditConfig::default(),
    };

    let stats = run(cfg).unwrap();

    let out = fs::read_to_string(&output).unwrap();
    let rej = fs::read_to_string(&report).unwrap();

    // Counts: v1, v2, and both decomposed v4 alleles lifted; v3 rejected.
    assert_eq!(stats.lifted, 4, "output:\n{out}");
    assert_eq!(stats.rejected, 1);

    // Header augmented with our flag definitions.
    assert!(out.contains("##INFO=<ID=SwappedAlleles"));

    // v1: clean SNV, unchanged, identity POS.
    assert!(
        out.contains("tgt\t5\tv1\tA\tG\t50\tPASS\tAF=0.1\tGT\t0/1"),
        "out:\n{out}"
    );

    // v2: REF/ALT swap — REF/ALT flipped, AF 0.25→0.75, AC 1→3, GT 1/1→0/0, flag.
    assert!(
        out.contains("tgt\t10\tv2\tT\tC\t60\tPASS\tAF=0.75;AC=3;AN=4;SwappedAlleles\tGT\t0/0"),
        "out:\n{out}"
    );

    // v4: multi-allelic decomposed into two bi-allelic lifted lines at POS 15.
    assert!(out.contains("tgt\t15\tv4\tA\tG\t70"), "out:\n{out}");
    assert!(out.contains("tgt\t15\tv4\tA\tT\t70"), "out:\n{out}");

    // v3: on an unmapped contig → rejected as NoTarget (never in the output).
    assert!(!out.contains("v3"), "v3 must not be lifted");
    assert!(
        rej.contains("NoTarget\tother\t3\tv3\tA\tG"),
        "reject:\n{rej}"
    );
}
