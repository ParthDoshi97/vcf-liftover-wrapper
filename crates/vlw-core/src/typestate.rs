//! The typestate pipeline: `VariantRecord<State>` and its consuming transitions.
//!
//! A single variant moves through four states in a fixed order:
//!
//! ```text
//! Raw --into_normalized--> Normalized --into_mapped--> Mapped --into_audited--> Audited
//! ```
//!
//! Each state is a distinct marker *type* carrying that stage's outputs, and the
//! transition functions live on the concrete state (`into_normalized` only
//! exists on `VariantRecord<Raw>`, and so on). That gives two compile-time
//! guarantees the architecture doc asks for:
//!
//! * **No stage can be skipped.** There is no `into_mapped` on `Raw`, so you
//!   cannot lift a record that was never normalized. The only public entry point
//!   is [`VariantRecord::new_raw`]; every other state is reachable *only* by
//!   walking the transitions in order.
//! * **A record cannot be used in the wrong stage.** Because each transition
//!   *consumes* `self` (takes `self` by value, not `&mut self`), the pre-state
//!   value is moved out and gone. You physically cannot hold a
//!   `VariantRecord<Raw>` and its `Normalized` successor at the same time, so a
//!   stale pre-normalization record can never leak into liftover. This is why
//!   the transitions consume rather than borrow.

use crate::byte_span::Bytes;
use crate::reason::ReasonCode;

/// Sealing prevents any type outside this crate from implementing [`State`], so
/// the set of pipeline states is closed and exhaustive.
mod sealed {
    pub trait Sealed {}
}

/// Marker trait for the four pipeline states. Sealed — not implementable
/// downstream.
pub trait State: sealed::Sealed {}

/// DNA strand for a mapped coordinate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    /// Chain maps this region to the same orientation (`qStrand == '+'`).
    Forward,
    /// Chain maps to the opposite orientation (`qStrand == '-'`); alleles must be
    /// reverse-complemented by the auditor.
    Reverse,
}

/// **State 1.** A freshly parsed, bi-allelic record straight from the VCF. Its
/// allele bytes still point into the shared input buffer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Raw {
    // Zero-sized-ish: Raw carries no extra computed data. Kept as a struct (not a
    // unit) so future raw-only metadata has a home without an API break.
    _private: (),
}
impl sealed::Sealed for Raw {}
impl State for Raw {}

/// **State 2.** Output of `normalizer.rs`: the record has been decomposed to
/// bi-allelic and its indels left-aligned / maximally extended.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Normalized {
    /// Net leftward shift (in bases) applied during left-alignment. `0` for
    /// already-canonical or non-indel records.
    pub alignment_shift: i64,
    /// Whether this record came from splitting a multi-allelic site.
    pub is_decomposed: bool,
}
impl sealed::Sealed for Normalized {}
impl State for Normalized {}

/// **State 3.** Output of the liftover + placement-resolution stage: either a
/// concrete target placement, or an explicit "could not place" outcome.
///
/// A rejected record still occupies this state (as [`Mapped::Unplaced`]) so it
/// continues through the typestate to `Audited` and lands in the rejected
/// report — nothing is dropped by skipping a stage.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Mapped {
    /// A concrete target placement.
    Placed {
        /// Target-assembly contig name (from the chain's query sequence). Owned
        /// because it originates in the chain file, not the input VCF buffer.
        target_chrom: String,
        /// 0-based target start of the REF interval (internal half-open convention).
        target_pos: u64,
        /// Orientation of the mapping.
        strand: Strand,
        /// `true` if this placement was recovered by Needleman-Wunsch anchor
        /// realignment after a chain-gap failure (sets `RealignedAnchor`).
        realigned: bool,
    },
    /// The record could not be placed; carries the reason (`NoTarget`,
    /// `IndelStraddlesMultipleIntervals`, `CannotLiftOver`, …).
    Unplaced {
        /// Why placement failed.
        reason: ReasonCode,
    },
}
impl sealed::Sealed for Mapped {}
impl State for Mapped {}

/// **State 4.** Output of `auditor.rs`: the mapped coordinate has been
/// cross-checked against the target FASTA and any REF/ALT swap, strand
/// inversion, or anchor realignment applied.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Audited {
    /// Non-fatal rewrites/flags applied while auditing (e.g. [`ReasonCode::SwappedAlleles`],
    /// [`ReasonCode::ReverseComplementedAlleles`], [`ReasonCode::RealignedAnchor`]).
    /// Empty means a clean, unmodified lift.
    pub flags: Vec<ReasonCode>,
    /// `Some(code)` if the variant was rejected: it must go to the rejected
    /// report, never the lifted output. `None` means it is safe to emit.
    pub rejected: Option<ReasonCode>,
}
impl sealed::Sealed for Audited {}
impl State for Audited {}

impl Audited {
    /// Whether this record should be written to the lifted output (`true`) rather
    /// than the rejected report (`false`).
    #[must_use]
    pub fn is_lifted(&self) -> bool {
        self.rejected.is_none()
    }
}

/// A single bi-allelic variant, parameterized by pipeline [`State`].
///
/// The common fields (coordinates, alleles, INFO/FORMAT payload) are shared by
/// every state; the `state` field holds the stage-specific outputs. Fields are
/// private so the only way to obtain a non-`Raw` record is through the
/// transitions — that is what makes "no stage skipped" a type-level fact rather
/// than a convention.
///
/// `Eq` is intentionally not derived: `qual: Option<f64>` is not `Eq`.
#[derive(Debug, Clone, PartialEq)]
pub struct VariantRecord<S: State> {
    chrom: Bytes,
    pos: u64,
    id: Bytes,
    ref_allele: Bytes,
    alt_allele: Bytes,
    qual: Option<f64>,
    info: Bytes,
    format: Bytes,
    samples: Bytes,
    state: S,
}

impl VariantRecord<Raw> {
    /// The single public entry point into the pipeline: build a `Raw` record
    /// from already-decomposed, bi-allelic parsed fields.
    ///
    /// Every downstream state is reachable only by transitioning from here, so
    /// this constructor is the one place record construction is allowed.
    #[allow(clippy::too_many_arguments)]
    #[must_use]
    pub fn new_raw(
        chrom: Bytes,
        pos: u64,
        id: Bytes,
        ref_allele: Bytes,
        alt_allele: Bytes,
        qual: Option<f64>,
        info: Bytes,
        format: Bytes,
        samples: Bytes,
    ) -> Self {
        Self {
            chrom,
            pos,
            id,
            ref_allele,
            alt_allele,
            qual,
            info,
            format,
            samples,
            state: Raw { _private: () },
        }
    }

    /// **Transition Raw → Normalized.** Consumes the raw record, left-aligning
    /// and minimally representing the (already bi-allelic) locus against the
    /// source `reference`.
    ///
    /// Takes `self` by value: normalization rewrites `POS`, `REF`, and `ALT`, so
    /// the pre-normalization record is meaningless and moving it out guarantees
    /// no caller keeps using it. `buffer` is the shared input buffer the record's
    /// span fields resolve against; `is_decomposed` is supplied by the
    /// [`decompose`](crate::normalizer::decompose) step that produced this record
    /// (it cannot be derived from a single bi-allelic record).
    ///
    /// The rewritten alleles become owned bytes ([`Bytes::Owned`]), and the
    /// computed [`Alignment::shift`](crate::normalizer::Alignment::shift) is
    /// recorded as `alignment_shift`.
    #[must_use]
    pub fn into_normalized(
        self,
        buffer: &[u8],
        reference: &impl crate::normalizer::ReferenceSequence,
        is_decomposed: bool,
    ) -> VariantRecord<Normalized> {
        let contig = self.chrom.resolve(buffer).to_vec();
        let ref_allele = self.ref_allele.resolve(buffer).to_vec();
        let alt_allele = self.alt_allele.resolve(buffer).to_vec();
        // VCF POS is 1-based inclusive; the aligner works in 0-based coordinates.
        let pos0 = self.pos.saturating_sub(1);

        let aligned =
            crate::normalizer::left_align(reference, &contig, pos0, &ref_allele, &alt_allele);

        let mut record = self.with_state(Normalized {
            alignment_shift: aligned.shift,
            is_decomposed,
        });
        record.pos = aligned.pos + 1; // back to 1-based POS
        record.ref_allele = Bytes::owned(aligned.ref_allele);
        record.alt_allele = Bytes::owned(aligned.alt_allele);
        record
    }
}

impl VariantRecord<Normalized> {
    /// **Transition Normalized → Mapped.** Consumes the normalized record.
    ///
    /// Consuming `self` enforces the pipeline order: liftover can only be applied
    /// to a `Normalized` value, and once mapped the un-lifted record is gone, so
    /// nothing downstream can accidentally re-lift stale source coordinates.
    #[must_use]
    pub fn into_mapped(self, mapped: Mapped) -> VariantRecord<Mapped> {
        self.with_state(mapped)
    }

    /// The stage-specific normalization outputs.
    #[must_use]
    pub fn normalization(&self) -> &Normalized {
        &self.state
    }
}

impl VariantRecord<Mapped> {
    /// **Transition Mapped → Audited.** Consumes the mapped record.
    ///
    /// The auditor may rewrite alleles (swap / reverse-complement) or reject the
    /// record; taking `self` by value means the un-audited `Mapped` value cannot
    /// be emitted by mistake — only an `Audited` record can reach the writer.
    #[must_use]
    pub fn into_audited(self, audited: Audited) -> VariantRecord<Audited> {
        self.with_state(audited)
    }

    /// The stage-specific mapping outputs.
    #[must_use]
    pub fn mapping(&self) -> &Mapped {
        &self.state
    }
}

impl VariantRecord<Audited> {
    /// The stage-specific audit outputs.
    #[must_use]
    pub fn audit(&self) -> &Audited {
        &self.state
    }
}

impl<S: State> VariantRecord<S> {
    /// Private state swap used by the transitions. Kept crate-private so it can
    /// never be used to jump states out of order from outside the transition
    /// methods — that is the whole point of the typestate.
    fn with_state<T: State>(self, state: T) -> VariantRecord<T> {
        VariantRecord {
            chrom: self.chrom,
            pos: self.pos,
            id: self.id,
            ref_allele: self.ref_allele,
            alt_allele: self.alt_allele,
            qual: self.qual,
            info: self.info,
            format: self.format,
            samples: self.samples,
            state,
        }
    }

    // --- Crate-internal setters (used by the auditor to rewrite a record onto
    // its target coordinate/alleles). Kept crate-private so external code cannot
    // mutate a record out from under the typestate guarantees.

    pub(crate) fn set_chrom(&mut self, value: Bytes) {
        self.chrom = value;
    }
    pub(crate) fn set_pos(&mut self, value: u64) {
        self.pos = value;
    }
    pub(crate) fn set_ref_allele(&mut self, value: Bytes) {
        self.ref_allele = value;
    }
    pub(crate) fn set_alt_allele(&mut self, value: Bytes) {
        self.alt_allele = value;
    }
    pub(crate) fn set_info(&mut self, value: Bytes) {
        self.info = value;
    }
    pub(crate) fn set_samples(&mut self, value: Bytes) {
        self.samples = value;
    }

    // --- Common accessors (available in every state) ---

    /// Source contig field.
    #[must_use]
    pub fn chrom(&self) -> &Bytes {
        &self.chrom
    }

    /// 1-based source position (VCF `POS`).
    #[must_use]
    pub fn pos(&self) -> u64 {
        self.pos
    }

    /// `ID` field.
    #[must_use]
    pub fn id(&self) -> &Bytes {
        &self.id
    }

    /// `REF` allele (may be owned after a rewrite).
    #[must_use]
    pub fn ref_allele(&self) -> &Bytes {
        &self.ref_allele
    }

    /// `ALT` allele (single, post-decomposition; may be owned after a rewrite).
    #[must_use]
    pub fn alt_allele(&self) -> &Bytes {
        &self.alt_allele
    }

    /// `QUAL`, if present.
    #[must_use]
    pub fn qual(&self) -> Option<f64> {
        self.qual
    }

    /// Raw `INFO` field bytes.
    #[must_use]
    pub fn info(&self) -> &Bytes {
        &self.info
    }

    /// Raw `FORMAT` field bytes.
    #[must_use]
    pub fn format(&self) -> &Bytes {
        &self.format
    }

    /// Raw per-sample columns.
    #[must_use]
    pub fn samples(&self) -> &Bytes {
        &self.samples
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::byte_span::ByteSpan;
    use crate::normalizer::SliceReference;

    // Backing input buffer shared by the tests: "chr21\t1000\t.\tG\tA"
    const BUF: &[u8] = b"chr21\t1000\t.\tG\tA";

    fn raw_snv() -> VariantRecord<Raw> {
        VariantRecord::new_raw(
            ByteSpan::new(0, 5).into(), // chr21
            1000,
            Bytes::owned(&b"."[..]),
            ByteSpan::new(13, 14).into(), // G
            ByteSpan::new(15, 16).into(), // A
            None,
            Bytes::owned(&b"."[..]),
            Bytes::owned(&b"GT"[..]),
            Bytes::owned(&b"0/1"[..]),
        )
    }

    #[test]
    fn raw_span_alleles_are_zero_copy_into_the_buffer() {
        let raw = raw_snv();
        assert_eq!(raw.chrom().resolve(BUF), b"chr21");
        assert_eq!(raw.ref_allele().resolve(BUF), b"G");
        assert_eq!(raw.alt_allele().resolve(BUF), b"A");
    }

    #[test]
    fn full_pipeline_walk_preserves_common_fields() {
        let raw = raw_snv();
        assert_eq!(raw.pos(), 1000);

        // A pure SNV (G→A): left-alignment is a no-op (last bases differ), so the
        // reference sequence is never consulted.
        let reference = SliceReference {
            contig: b"chr21",
            sequence: b"",
        };
        let normalized = raw.into_normalized(BUF, &reference, false);
        assert_eq!(normalized.normalization().alignment_shift, 0);
        assert!(!normalized.normalization().is_decomposed);
        assert_eq!(normalized.pos(), 1000); // common field carried through
        assert_eq!(normalized.ref_allele().resolve(&[]), b"G"); // now owned
        assert_eq!(normalized.alt_allele().resolve(&[]), b"A");

        let mapped = normalized.into_mapped(Mapped::Placed {
            target_chrom: "chr21".to_string(),
            target_pos: 1042,
            strand: Strand::Forward,
            realigned: false,
        });
        assert!(matches!(
            mapped.mapping(),
            Mapped::Placed {
                target_pos: 1042,
                ..
            }
        ));
        assert_eq!(mapped.pos(), 1000); // source pos still available

        let audited = mapped.into_audited(Audited {
            flags: vec![],
            rejected: None,
        });
        assert!(audited.audit().is_lifted());
        assert_eq!(audited.pos(), 1000);
    }

    #[test]
    fn rejected_record_is_not_lifted() {
        let reference = SliceReference {
            contig: b"chr21",
            sequence: b"",
        };
        let audited = raw_snv()
            .into_normalized(BUF, &reference, false)
            .into_mapped(Mapped::Placed {
                target_chrom: "chr21".to_string(),
                target_pos: 1042,
                strand: Strand::Forward,
                realigned: false,
            })
            .into_audited(Audited {
                flags: vec![],
                rejected: Some(ReasonCode::MismatchedRefAllele),
            });
        assert!(!audited.audit().is_lifted());
        assert_eq!(
            audited.audit().rejected,
            Some(ReasonCode::MismatchedRefAllele)
        );
    }
}
