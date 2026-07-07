//! `vlw-core` — the reference-assembly liftover engine behind `vcf-liftover-wrapper`.
//!
//! The crate is split so the correctness-critical logic is unit-testable
//! independent of CLI/IO glue. Phase 1 (this scaffold) establishes the two
//! foundations everything else builds on:
//!
//! * [`byte_span`] — the zero-copy [`ByteSpan`]/[`Bytes`] field model.
//! * [`typestate`] — the `Raw → Normalized → Mapped → Audited` pipeline, whose
//!   consuming transitions make "no stage may be skipped" a compile-time fact.
//! * [`reason`] — the machine-readable [`ReasonCode`] taxonomy, so nothing is
//!   ever silently dropped.
//!
//! Later phases add the module bodies:
//! * `normalizer` (Phase 3) — decomposition + left-alignment.
//! * `liftover` (Phase 2) — chain-file coordinate projection.
//! * `auditor` (Phase 4) — FASTA cross-check, swap/strand/realign handling.
//!
//! Those modules depend on `chainfile`, `coitrees`, and `noodles`, which are not
//! present in the current offline environment; see the workspace `BLOCKERS.md`.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod auditor;
pub mod byte_span;
pub mod liftover;
pub mod normalizer;
pub mod reason;
pub mod typestate;

pub use auditor::{audit, reverse_complement, AuditConfig};
pub use byte_span::{ByteSpan, Bytes};
pub use liftover::{ChainMachine, LiftError, LiftResult, TargetInterval};
pub use normalizer::{
    decompose, left_align, Alignment, Decomposed, ReferenceSequence, SliceReference,
};
pub use reason::ReasonCode;
pub use typestate::{Audited, Mapped, Normalized, Raw, State, Strand, VariantRecord};
