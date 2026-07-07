//! Property tests for the Phase 2 coordinate math, exercised through the public
//! [`ChainMachine`] API.
//!
//! These complement the hand-checked unit cases in `src/liftover.rs` by fuzzing
//! many random intervals against synthetic chains where the correct answer is
//! known in closed form.

use proptest::prelude::*;
use vlw_core::{ChainMachine, LiftResult, Strand};

/// Size of the synthetic chains used below.
const SIZE: u64 = 1000;

/// Forward ungapped chain mapping `seq0[0,SIZE)` to `seq1[OFFSET, OFFSET+SIZE)`.
fn forward_chain(offset: u64) -> ChainMachine {
    // chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
    let qsize = offset + SIZE;
    let data = format!(
        "chain 0 seq0 {SIZE} + 0 {SIZE} seq1 {qsize} + {offset} {qend} 0\n{SIZE}",
        qend = offset + SIZE
    );
    ChainMachine::from_reader(data.as_bytes()).expect("valid forward chain")
}

/// Negative-strand ungapped chain mapping `seq0[0,SIZE)` to `seq1` on `-`.
fn negative_chain() -> ChainMachine {
    let data = format!("chain 0 seq0 {SIZE} + 0 {SIZE} seq1 {SIZE} - 0 {SIZE} 0\n{SIZE}");
    ChainMachine::from_reader(data.as_bytes()).expect("valid negative chain")
}

/// Identity self-chain `seq0 -> seq0`, for round-trip testing.
fn self_chain() -> ChainMachine {
    let data = format!("chain 0 seq0 {SIZE} + 0 {SIZE} seq0 {SIZE} + 0 {SIZE} 0\n{SIZE}");
    ChainMachine::from_reader(data.as_bytes()).expect("valid self chain")
}

prop_compose! {
    /// A random non-empty interval `[start, end)` inside `[0, SIZE)`.
    fn interval()(start in 0u64..SIZE)(start in Just(start), end in (start + 1)..=SIZE)
        -> (u64, u64) {
        (start, end)
    }
}

proptest! {
    /// For an ungapped forward block, the mapped interval has the same length as
    /// the source and is offset by exactly the chain's query offset.
    #[test]
    fn forward_ungapped_preserves_length_and_applies_offset(
        (start, end) in interval(),
        offset in 0u64..5_000,
    ) {
        let m = forward_chain(offset);
        match m.lift_interval("seq0", start, end) {
            LiftResult::Mapped(t) => {
                prop_assert_eq!(t.len(), end - start);
                prop_assert_eq!(t.start, start + offset);
                prop_assert_eq!(t.end, end + offset);
                prop_assert_eq!(t.strand, Strand::Forward);
                prop_assert_eq!(t.contig, "seq1");
            }
            other => prop_assert!(false, "expected Mapped, got {:?}", other),
        }
    }

    /// For an ungapped negative-strand block of size `SIZE`, forward reference
    /// `[s, e)` maps to forward query `[SIZE - e, SIZE - s)` with Reverse
    /// orientation — the UCSC projection, checked against chainfile's output.
    #[test]
    fn negative_strand_matches_projection_formula((start, end) in interval()) {
        let m = negative_chain();
        match m.lift_interval("seq0", start, end) {
            LiftResult::Mapped(t) => {
                prop_assert_eq!(t.strand, Strand::Reverse);
                prop_assert_eq!(t.start, SIZE - end);   // q_fwd_start = qSize - q_end
                prop_assert_eq!(t.end, SIZE - start);   // q_fwd_end   = qSize - q_start
                prop_assert_eq!(t.len(), end - start);  // length preserved
            }
            other => prop_assert!(false, "expected Mapped, got {:?}", other),
        }
    }

    /// Lifting through an identity self-chain and back returns the original
    /// coordinates (reciprocal round-trip).
    #[test]
    fn round_trip_self_chain_returns_origin((start, end) in interval()) {
        let m = self_chain();
        let LiftResult::Mapped(fwd) = m.lift_interval("seq0", start, end) else {
            prop_assert!(false, "forward lift failed");
            unreachable!()
        };
        prop_assert_eq!((fwd.start, fwd.end), (start, end));

        let LiftResult::Mapped(back) = m.lift_interval(&fwd.contig, fwd.start, fwd.end) else {
            prop_assert!(false, "reverse lift failed");
            unreachable!()
        };
        prop_assert_eq!((back.start, back.end), (start, end));
    }
}
