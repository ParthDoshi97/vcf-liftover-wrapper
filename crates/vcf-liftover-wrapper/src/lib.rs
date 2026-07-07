//! Library surface of `vcf-liftover-wrapper`: the streaming pipeline and its I/O
//! glue, exposed so integration tests can drive [`pipeline::run`] end-to-end.
//! The `main.rs` binary is a thin CLI wrapper over this crate.

pub mod parser;
pub mod pipeline;
pub mod reference;
