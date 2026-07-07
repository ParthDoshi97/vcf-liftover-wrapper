//! Reference-assembly access for the pipeline.
//!
//! Reference sequences are loaded fully into memory and shared read-only across
//! worker threads (an `Arc<InMemoryReference>`). This keeps thread-safety trivial
//! and, for a chr21-scale fixture, costs only tens of MB. Whole-genome runs could
//! swap this for `noodles-fasta`'s indexed random access to bound memory; the
//! [`vlw_core::ReferenceSequence`] abstraction means the auditor/normalizer would
//! not change.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufReader, Read};
use std::path::Path;

use anyhow::Context;
use vlw_core::ReferenceSequence;

/// An in-memory, multi-contig reference. Bases are stored uppercased so
/// comparisons against (uppercase) VCF alleles are direct.
#[derive(Debug, Default, Clone)]
pub struct InMemoryReference {
    contigs: HashMap<Vec<u8>, Vec<u8>>,
}

impl InMemoryReference {
    /// Builds directly from a name→sequence map (used in tests).
    #[must_use]
    pub fn from_map(contigs: HashMap<Vec<u8>, Vec<u8>>) -> Self {
        let contigs = contigs
            .into_iter()
            .map(|(k, v)| (k, v.to_ascii_uppercase()))
            .collect();
        Self { contigs }
    }

    /// Loads every record from a FASTA file, transparently gzip/bgzf-decompressing
    /// when the data is compressed (detected by magic bytes).
    ///
    /// # Errors
    /// Returns an error if the file cannot be read or parsed as FASTA.
    pub fn from_fasta_path(path: impl AsRef<Path>) -> anyhow::Result<Self> {
        let path = path.as_ref();
        let mut file =
            File::open(path).with_context(|| format!("opening FASTA {}", path.display()))?;
        let mut magic = [0u8; 2];
        let is_gzip = file
            .read(&mut magic)
            .map(|n| n == 2 && magic == [0x1f, 0x8b])?;
        let file = File::open(path)?;

        let reader: Box<dyn Read> = if is_gzip {
            Box::new(flate2::read::MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        let mut reader = noodles_fasta::io::Reader::new(BufReader::new(reader));

        let mut contigs = HashMap::new();
        for result in reader.records() {
            let record = result.context("parsing FASTA record")?;
            let name = record.name().to_vec();
            let seq = record.sequence().as_ref().to_ascii_uppercase();
            contigs.insert(name, seq);
        }
        Ok(Self { contigs })
    }

    /// Number of contigs loaded.
    #[must_use]
    pub fn len(&self) -> usize {
        self.contigs.len()
    }

    /// Whether no contigs are loaded.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs.is_empty()
    }
}

impl ReferenceSequence for InMemoryReference {
    fn base_at(&self, contig: &[u8], pos: u64) -> Option<u8> {
        let seq = self.contigs.get(contig)?;
        usize::try_from(pos).ok().and_then(|i| seq.get(i).copied())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn in_memory_reference_reads_bases() {
        let mut m = HashMap::new();
        m.insert(b"chr1".to_vec(), b"acgtACGT".to_vec());
        let r = InMemoryReference::from_map(m);
        assert_eq!(r.base_at(b"chr1", 0), Some(b'A')); // uppercased
        assert_eq!(r.base_at(b"chr1", 7), Some(b'T'));
        assert_eq!(r.base_at(b"chr1", 8), None);
        assert_eq!(r.base_at(b"chrX", 0), None);
        assert_eq!(r.fetch(b"chr1", 0, 4), Some(b"ACGT".to_vec()));
    }
}
