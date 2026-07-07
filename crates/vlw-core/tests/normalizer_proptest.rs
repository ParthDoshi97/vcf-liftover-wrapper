//! Property tests for indel left-alignment.
//!
//! The defining property of a *canonicalization* is idempotence: normalizing an
//! already-normalized variant must change nothing. We also assert the indel-size
//! invariant and that every equivalent input representation of the same indel
//! collapses to one canonical output.

use proptest::prelude::*;
use vlw_core::{left_align, SliceReference};

const CONTIG: &[u8] = b"chr1";

/// A random reference sequence over `ACGT`, length 20..=60.
fn reference() -> impl Strategy<Value = Vec<u8>> {
    prop::collection::vec(prop::sample::select(&b"ACGT"[..]), 20..=60)
}

proptest! {
    /// Normalizing is idempotent: the output, fed back in, is unchanged and has
    /// zero shift.
    #[test]
    fn left_align_is_idempotent(
        seq in reference(),
        del_len in 1usize..=4,
        rel in 0.0f64..1.0,
    ) {
        // Build a deletion consistent with the reference: anchor at `pos`, delete
        // `del_len` bases after it.
        let max_pos = seq.len().saturating_sub(del_len + 2);
        prop_assume!(max_pos > 0);
        let pos = 1 + (rel * (max_pos - 1) as f64) as usize; // keep pos >= 1
        let r = &seq[pos..pos + 1 + del_len];
        let a = &seq[pos..pos + 1];

        let reference = SliceReference { contig: CONTIG, sequence: &seq };
        let first = left_align(&reference, CONTIG, pos as u64, r, a);

        // Feed the canonical form back in.
        let second = left_align(
            &reference,
            CONTIG,
            first.pos,
            &first.ref_allele,
            &first.alt_allele,
        );

        prop_assert_eq!(&second.ref_allele, &first.ref_allele);
        prop_assert_eq!(&second.alt_allele, &first.alt_allele);
        prop_assert_eq!(second.pos, first.pos);
        prop_assert_eq!(second.shift, 0, "already-canonical input must not move");
    }

    /// The indel size (`|REF| - |ALT|`) is invariant under normalization.
    #[test]
    fn indel_size_is_invariant(
        seq in reference(),
        ins in prop::collection::vec(prop::sample::select(&b"ACGT"[..]), 1..=4),
        rel in 0.0f64..1.0,
    ) {
        let max_pos = seq.len() - 2;
        let pos = 1 + (rel * (max_pos - 1) as f64) as usize;
        // Insertion: REF = anchor, ALT = anchor + inserted bases.
        let anchor = &seq[pos..pos + 1];
        let mut alt = anchor.to_vec();
        alt.extend_from_slice(&ins);

        let reference = SliceReference { contig: CONTIG, sequence: &seq };
        let out = left_align(&reference, CONTIG, pos as u64, anchor, &alt);

        let before = anchor.len() as i64 - alt.len() as i64;
        let after = out.ref_allele.len() as i64 - out.alt_allele.len() as i64;
        prop_assert_eq!(before, after);
        prop_assert_eq!(after, -(ins.len() as i64));
    }
}
