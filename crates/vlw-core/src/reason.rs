//! Machine-readable reason codes for rejected or flagged variants.
//!
//! A core requirement from the architecture doc: **nothing is ever silently
//! dropped**. Every variant that fails to lift cleanly, or that is lifted only
//! after a rewrite (swap / reverse-complement), carries a [`ReasonCode`] so
//! downstream clinical tooling can filter and report by category.
//!
//! The taxonomy mirrors Picard `LiftoverVcf`'s FILTER values as a starting
//! point, extended with the cases BCFtools/liftover handles that Picard does
//! not (indel swaps, chain-gap realignment outcomes, STR ambiguity).

use std::fmt;

/// Why a variant was rejected, or what rewrite was applied to lift it.
///
/// This is an `enum`, not a free-form string, precisely so downstream tooling
/// can match exhaustively and so new categories force a compile-time review of
/// every consumer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ReasonCode {
    // --- Rejections (variant not emitted to the lifted output) ---
    /// The target reference base(s) do not match the record's REF allele, and
    /// no swap / strand explanation applied. Mirrors Picard `MismatchedRefAllele`.
    MismatchedRefAllele,
    /// The source interval spans more than one chain block; the indel could not
    /// be realigned across the boundary. Mirrors Picard
    /// `IndelStraddlesMultipleIntervals`.
    IndelStraddlesMultipleIntervals,
    /// No chain block overlaps the source coordinate at all. Mirrors Picard
    /// `NoTarget`.
    NoTarget,
    /// A generic "could not lift" — e.g. chain-gap realignment was attempted but
    /// failed or was ambiguous. Mirrors Picard `CannotLiftOver`. Pair with a
    /// human-readable detail string at the report layer.
    CannotLiftOver,
    /// The locus sits in a repeat context and, after realignment, neither the
    /// shifted nor unshifted allele matches the target reference, so no
    /// representation can be chosen non-arbitrarily.
    StrAmbiguous,
    /// The record's contig name could not be reconciled with the chain/FASTA
    /// naming convention (e.g. `chr21` vs `21`), or the source build looks wrong.
    ContigMismatch,

    // --- Rewrites (variant IS emitted, but altered — flagged for provenance) ---
    /// REF and ALT were swapped (the target reference matches the record's ALT).
    /// Applies to SNVs *and* indels. Mirrors Picard `SwappedAlleles`.
    SwappedAlleles,
    /// Alleles were reverse-complemented because the chain maps this region to
    /// the opposite strand. Mirrors Picard `ReverseComplementedAlleles`.
    ReverseComplementedAlleles,
    /// The indel's 3' anchor was recovered by Needleman-Wunsch realignment
    /// against the local target reference after a small chain gap (the
    /// BCFtools/liftover differentiator). Emitted, but flagged so the rescue is
    /// auditable.
    RealignedAnchor,
}

impl ReasonCode {
    /// Whether a variant carrying this code is *dropped* from the lifted output
    /// (`true`) or *emitted with a rewrite/flag* (`false`).
    #[must_use]
    pub const fn is_rejection(self) -> bool {
        match self {
            ReasonCode::MismatchedRefAllele
            | ReasonCode::IndelStraddlesMultipleIntervals
            | ReasonCode::NoTarget
            | ReasonCode::CannotLiftOver
            | ReasonCode::StrAmbiguous
            | ReasonCode::ContigMismatch => true,
            ReasonCode::SwappedAlleles
            | ReasonCode::ReverseComplementedAlleles
            | ReasonCode::RealignedAnchor => false,
        }
    }

    /// The stable, machine-readable tag written to FILTER/INFO and the rejected
    /// report. These strings are part of the tool's output contract — keep them
    /// aligned with Picard where a Picard equivalent exists.
    #[must_use]
    pub const fn tag(self) -> &'static str {
        match self {
            ReasonCode::MismatchedRefAllele => "MismatchedRefAllele",
            ReasonCode::IndelStraddlesMultipleIntervals => "IndelStraddlesMultipleIntervals",
            ReasonCode::NoTarget => "NoTarget",
            ReasonCode::CannotLiftOver => "CannotLiftOver",
            ReasonCode::StrAmbiguous => "StrAmbiguous",
            ReasonCode::ContigMismatch => "ContigMismatch",
            ReasonCode::SwappedAlleles => "SwappedAlleles",
            ReasonCode::ReverseComplementedAlleles => "ReverseComplementedAlleles",
            ReasonCode::RealignedAnchor => "RealignedAnchor",
        }
    }
}

impl fmt::Display for ReasonCode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.tag())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejections_and_rewrites_are_partitioned() {
        assert!(ReasonCode::NoTarget.is_rejection());
        assert!(ReasonCode::MismatchedRefAllele.is_rejection());
        assert!(!ReasonCode::SwappedAlleles.is_rejection());
        assert!(!ReasonCode::RealignedAnchor.is_rejection());
    }

    #[test]
    fn tags_are_stable() {
        assert_eq!(ReasonCode::SwappedAlleles.tag(), "SwappedAlleles");
        assert_eq!(ReasonCode::SwappedAlleles.to_string(), "SwappedAlleles");
    }
}
