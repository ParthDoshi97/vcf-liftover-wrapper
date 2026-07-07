//! Chain-file coordinate projection (Phase 2).
//!
//! This module wraps [`chainfile`]'s liftover machine. It does **not**
//! reimplement chain parsing, the interval index, or the strand projection —
//! `chainfile` (backed by `omics` coordinates and a `rust-lapper`/`coitrees`
//! interval index) owns all of that. Our job is to:
//!
//! 1. present a small, VCF-flavored [`lift_interval`](ChainMachine::lift_interval)
//!    API over half-open reference coordinates, and
//! 2. classify the machine's output into the three cases the pipeline cares
//!    about: a clean single-block lift, an indel that straddles a chain gap
//!    ([`LiftResult::MultiBlock`]), or no overlapping chain
//!    ([`LiftResult::NoChain`]).
//!
//! ## Coordinate convention
//!
//! `lift_interval` takes **0-based, half-open** `[start, end)` reference
//! coordinates on the forward strand — the same convention as `omics`' interbase
//! system, and the natural internal representation for the pipeline. VCF's
//! 1-based inclusive `POS` is converted to this convention at the record
//! boundary (Phase 3/5), not here, so this stays a clean coordinate function and
//! the 0-based↔1-based seam lives in exactly one place.
//!
//! ## Strand projection (why we don't compute `qSize - x` ourselves)
//!
//! For a negative-strand (`qStrand == '-'`) chain, `omics` already returns the
//! query interval in **forward genomic coordinates**, merely *ordered* in strand
//! direction (its `start` position is numerically greater than its `end`). This
//! was verified against `chainfile`'s own negative-strand tests, e.g. a `+`→`-`
//! chain of size 10 maps reference `[1, 7)` to query `start=9, end=3` — i.e. the
//! forward interval `[3, 9)` = `[qSize - 7, qSize - 1)`, exactly UCSC's
//! `q_fwd_start = qSize - q_end`, `q_fwd_end = qSize - q_start`. So we recover
//! forward coordinates by taking `(min, max)` of the two endpoint positions and
//! read the orientation from the interval's own strand. We never recompute the
//! projection independently.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;

use chainfile::liftover::machine::{Builder, Machine};
use omics::coordinate::interbase::Coordinate;
use omics::coordinate::interval::interbase::Interval;
use omics::coordinate::{Contig, Strand as OmicsStrand};

use crate::typestate::Strand;

/// Errors that can occur while loading or building a chain machine.
#[derive(Debug, thiserror::Error)]
pub enum LiftError {
    /// The chain file could not be read from disk.
    #[error("reading chain file: {0}")]
    Io(#[from] io::Error),

    /// The chain file could not be parsed / the machine could not be built.
    /// `chainfile`'s error is stringified because it is not a stable public type.
    #[error("building liftover machine from chain file: {0}")]
    ChainLoad(String),
}

/// A projected target interval, in **0-based half-open forward** coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TargetInterval {
    /// Target (query) contig name, from the chain.
    pub contig: String,
    /// Forward start, inclusive (0-based).
    pub start: u64,
    /// Forward end, exclusive.
    pub end: u64,
    /// Orientation of the mapping: [`Strand::Reverse`] means alleles must be
    /// reverse-complemented downstream (auditor).
    pub strand: Strand,
}

impl TargetInterval {
    /// Length of the interval in bases.
    #[must_use]
    pub fn len(&self) -> u64 {
        self.end - self.start
    }

    /// Whether the interval is zero-width.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.start == self.end
    }
}

/// The outcome of lifting a single reference interval.
///
/// Deliberately does *not* merge a multi-block result into one span: an indel
/// whose source interval straddles a chain gap must be surfaced as
/// [`LiftResult::MultiBlock`] so the auditor can decide realign-vs-reject
/// (`IndelStraddlesMultipleIntervals`) rather than silently emitting a wrong
/// coordinate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LiftResult {
    /// Simple in-block lift: exactly one contiguous mapping segment.
    Mapped(TargetInterval),
    /// The source interval spans more than one chain block (a gap in between).
    /// Segments are ordered by their reference start position.
    MultiBlock(Vec<TargetInterval>),
    /// No chain block overlaps the source interval (Picard `NoTarget`).
    NoChain,
}

/// A loaded, indexed chain file ready to lift intervals.
#[derive(Debug)]
pub struct ChainMachine {
    machine: Machine,
}

impl ChainMachine {
    /// Builds a machine from any buffered reader over chain-file text.
    ///
    /// # Errors
    /// Returns [`LiftError::ChainLoad`] if the chain data cannot be parsed.
    pub fn from_reader<R: BufRead>(reader: R) -> Result<Self, LiftError> {
        let reader = chainfile::Reader::new(reader);
        let machine = Builder
            .try_build_from(reader)
            .map_err(|e| LiftError::ChainLoad(e.to_string()))?;
        Ok(Self { machine })
    }

    /// Loads a chain file from disk, transparently gzip-decompressing it when the
    /// data is gzip-compressed (`.chain.gz`), detected by magic bytes.
    ///
    /// # Errors
    /// Returns [`LiftError::Io`] on read failure, [`LiftError::ChainLoad`] on
    /// parse failure.
    pub fn from_path(path: impl AsRef<Path>) -> Result<Self, LiftError> {
        let mut file = File::open(path.as_ref())?;
        let mut magic = [0u8; 2];
        let n = read_up_to(&mut file, &mut magic)?;
        // Re-open rather than seek so this works on any Read (and keeps the code
        // obvious); chain files are small enough that a second open is cheap.
        let file = File::open(path.as_ref())?;
        if n == 2 && magic == [0x1f, 0x8b] {
            let decoder = flate2::read::MultiGzDecoder::new(file);
            Self::from_reader(BufReader::new(decoder))
        } else {
            Self::from_reader(BufReader::new(file))
        }
    }

    /// Lifts the forward reference interval `chrom:[start, end)` to the target
    /// assembly.
    ///
    /// `start` and `end` are 0-based half-open forward coordinates; `start` must
    /// be strictly less than `end`. Post-normalization VCF records always have a
    /// REF span of at least one base, so this precondition always holds for
    /// pipeline callers.
    ///
    /// When multiple chains overlap the interval, the best-scoring chain is
    /// chosen (matching UCSC `liftOver`), using `chainfile`'s score-descending
    /// ordering.
    ///
    /// # Panics
    /// Panics if `start >= end` (an empty interval is a caller bug here).
    #[must_use]
    pub fn lift_interval(&self, chrom: &str, start: u64, end: u64) -> LiftResult {
        assert!(
            start < end,
            "lift_interval requires start < end (got {start}..{end})"
        );

        // Reference queries are always on the forward strand: VCF coordinates are
        // defined on the plus strand of the reference assembly.
        let from = Coordinate::new(Contig::new_unchecked(chrom), OmicsStrand::Positive, start);
        let to = Coordinate::new(Contig::new_unchecked(chrom), OmicsStrand::Positive, end);
        let interval = match Interval::try_new(from, to) {
            Ok(interval) => interval,
            // An unconstructable interval means nothing can overlap it.
            Err(_) => return LiftResult::NoChain,
        };

        let results = match self.machine.liftover(interval) {
            Some(results) if !results.is_empty() => results,
            _ => return LiftResult::NoChain,
        };

        // `results` is sorted best-chain-first by chainfile; take the top chain.
        let best = &results[0];
        let segments: Vec<TargetInterval> = best
            .segments()
            .iter()
            .map(|pair| target_from_query(pair.query()))
            .collect();

        match segments.len() {
            0 => LiftResult::NoChain, // machine guarantees ≥1, but stay total.
            1 => LiftResult::Mapped(segments.into_iter().next().unwrap()),
            _ => LiftResult::MultiBlock(segments),
        }
    }
}

/// Converts an `omics` query interval into a forward-coordinate [`TargetInterval`].
///
/// The two endpoint positions are ordered `(min, max)` because for a
/// negative-strand mapping `omics` reports them in strand order (start > end);
/// the underlying values are already forward genomic coordinates (see module
/// docs), so ordering them is all that is required — no `qSize - x` arithmetic.
fn target_from_query(query: &Interval) -> TargetInterval {
    let a = query.start().position().get();
    let b = query.end().position().get();
    let (start, end) = (a.min(b), a.max(b));
    let strand = match query.strand() {
        OmicsStrand::Positive => Strand::Forward,
        OmicsStrand::Negative => Strand::Reverse,
    };
    TargetInterval {
        contig: query.contig().as_str().to_string(),
        start,
        end,
        strand,
    }
}

/// Reads up to `buf.len()` bytes, tolerating short reads (returns count read).
fn read_up_to<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(ref e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

#[cfg(test)]
mod tests {
    use super::*;

    // --- Chain-file mini-fixtures -------------------------------------------
    //
    // Chain header format:
    //   chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
    // followed by ungapped-block sizes / gap lines.

    fn machine_from(data: &[u8]) -> ChainMachine {
        ChainMachine::from_reader(data).expect("valid chain fixture")
    }

    #[test]
    fn simple_in_block_maps_to_single_interval() {
        // Identity-ish: seq0[0,10) -> seq1[0,10), both forward, ungapped.
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 + 0 10 0\n10");
        match m.lift_interval("seq0", 1, 7) {
            LiftResult::Mapped(t) => {
                assert_eq!(t.contig, "seq1");
                assert_eq!((t.start, t.end), (1, 7));
                assert_eq!(t.strand, Strand::Forward);
            }
            other => panic!("expected Mapped, got {other:?}"),
        }
    }

    #[test]
    fn ungapped_block_preserves_length() {
        let m = machine_from(b"chain 0 seq0 100 + 0 100 seq1 100 + 0 100 0\n100");
        for (s, e) in [(0u64, 1u64), (10, 20), (50, 99), (3, 4)] {
            match m.lift_interval("seq0", s, e) {
                LiftResult::Mapped(t) => {
                    assert_eq!(t.len(), e - s, "length preserved for {s}..{e}")
                }
                other => panic!("expected Mapped for {s}..{e}, got {other:?}"),
            }
        }
    }

    #[test]
    fn no_overlapping_chain_is_no_chain() {
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 + 0 10 0\n10");
        assert_eq!(m.lift_interval("seqX", 1, 5), LiftResult::NoChain);
    }

    #[test]
    fn gapped_chain_straddle_is_multiblock() {
        // Two ungapped blocks of 4, separated by a 2bp gap on both sides:
        //   ref [0,4) & [6,10) -> query [0,4) & [6,10); ref [4,6) is a gap.
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 + 0 10 0\n4\t2\t2\n4");
        match m.lift_interval("seq0", 2, 8) {
            LiftResult::MultiBlock(segs) => {
                assert_eq!(segs.len(), 2, "interval straddles the gap → 2 segments");
                assert!(
                    segs[0].start <= segs[1].start,
                    "segments ordered by ref start"
                );
            }
            other => panic!("expected MultiBlock, got {other:?}"),
        }
        // An interval fully inside the first block stays single.
        assert!(matches!(
            m.lift_interval("seq0", 0, 3),
            LiftResult::Mapped(_)
        ));
    }

    // --- Hand-checked negative-strand cases ---------------------------------
    // For a +→- chain of qSize S, forward reference [s,e) maps to forward query
    // [S-e, S-s) with Reverse orientation. Each case is worked by hand below.

    #[test]
    fn negative_strand_hand_checked_cases() {
        // qSize = 10, +→- ungapped.
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 - 0 10 0\n10");
        let cases = [
            // (start, end) -> (expected_fwd_start, expected_fwd_end)
            (1u64, 7u64, 3u64, 9u64), // 10-7=3 .. 10-1=9   (the worked example)
            (0, 10, 0, 10),           // whole block
            (0, 1, 9, 10),            // 10-1=9 .. 10-0=10
            (9, 10, 0, 1),            // 10-10=0 .. 10-9=1
            (4, 6, 4, 6),             // 10-6=4 .. 10-4=6   (symmetric midpoint)
        ];
        for (s, e, xs, xe) in cases {
            match m.lift_interval("seq0", s, e) {
                LiftResult::Mapped(t) => {
                    assert_eq!(t.strand, Strand::Reverse, "case {s}..{e}");
                    assert_eq!((t.start, t.end), (xs, xe), "forward coords for {s}..{e}");
                    assert_eq!(
                        t.len(),
                        e - s,
                        "length preserved on reverse strand for {s}..{e}"
                    );
                }
                other => panic!("expected Mapped for {s}..{e}, got {other:?}"),
            }
        }
    }

    #[test]
    fn positive_reference_through_negative_chain_flags_reverse() {
        // Sanity: a forward-strand SNV through a -strand chain is Reverse.
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 - 0 10 0\n10");
        let LiftResult::Mapped(t) = m.lift_interval("seq0", 5, 6) else {
            panic!("expected Mapped");
        };
        assert_eq!(t.strand, Strand::Reverse);
        assert_eq!((t.start, t.end), (4, 5)); // 10-6=4 .. 10-5=5
    }

    #[test]
    fn round_trip_identity_self_chain() {
        // A self-chain (seq0->seq0, identity) round-trips coordinates exactly.
        let m = machine_from(b"chain 0 seq0 100 + 0 100 seq0 100 + 0 100 0\n100");
        for (s, e) in [(1u64, 2u64), (10, 40), (0, 100), (75, 76)] {
            let LiftResult::Mapped(fwd) = m.lift_interval("seq0", s, e) else {
                panic!("forward lift {s}..{e}");
            };
            assert_eq!((fwd.start, fwd.end), (s, e));
            // Lift the mapped interval back through the same self-chain.
            let LiftResult::Mapped(back) = m.lift_interval(&fwd.contig, fwd.start, fwd.end) else {
                panic!("reverse lift {s}..{e}");
            };
            assert_eq!((back.start, back.end), (s, e), "round trip {s}..{e}");
        }
    }

    #[test]
    #[should_panic(expected = "start < end")]
    fn empty_interval_panics() {
        let m = machine_from(b"chain 0 seq0 10 + 0 10 seq1 10 + 0 10 0\n10");
        let _ = m.lift_interval("seq0", 5, 5);
    }
}
