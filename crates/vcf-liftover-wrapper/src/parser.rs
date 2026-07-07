//! Zero-copy VCF input: memory-map (or decompress) the file and split data lines
//! into [`VariantRecord<Raw>`] whose fields are [`ByteSpan`]s into the shared
//! buffer. Line-splitting is intentionally hand-rolled (per the architecture's
//! zero-copy design); allele *semantics* are handled by `vlw-core`, not here.

use std::fs::File;
use std::io::Read;
use std::path::Path;

use anyhow::Context;
use vlw_core::{ByteSpan, Bytes, Raw, VariantRecord};

/// The shared input buffer: either a memory map (plain VCF, truly zero-copy) or
/// an owned decompressed buffer (`.vcf.gz`).
pub enum Buffer {
    /// Memory-mapped plain file.
    Mmap(memmap2::Mmap),
    /// Fully decompressed bytes.
    Owned(Vec<u8>),
}

impl Buffer {
    /// The backing bytes.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        match self {
            Buffer::Mmap(m) => m,
            Buffer::Owned(v) => v,
        }
    }
}

/// Loads the input, memory-mapping plain files and decompressing gzip/bgzf
/// (`.vcf.gz`) into an owned buffer.
///
/// # Errors
/// Returns an error if the file cannot be opened, mapped, or decompressed.
pub fn load_input(path: impl AsRef<Path>) -> anyhow::Result<Buffer> {
    let path = path.as_ref();
    let mut file = File::open(path).with_context(|| format!("opening input {}", path.display()))?;
    let mut magic = [0u8; 2];
    let is_gzip = file
        .read(&mut magic)
        .map(|n| n == 2 && magic == [0x1f, 0x8b])?;

    if is_gzip {
        let file = File::open(path)?;
        let mut buf = Vec::new();
        flate2::read::MultiGzDecoder::new(file)
            .read_to_end(&mut buf)
            .context("decompressing gzip input")?;
        Ok(Buffer::Owned(buf))
    } else {
        let file = File::open(path)?;
        // SAFETY: we only read the map; the input file is not expected to be
        // mutated concurrently for the duration of the run.
        let mmap = unsafe { memmap2::Mmap::map(&file) }
            .with_context(|| format!("memory-mapping {}", path.display()))?;
        Ok(Buffer::Mmap(mmap))
    }
}

/// The split point between header and data.
pub struct Layout {
    /// The full header text (every `#`-prefixed line), owned for output.
    pub header: Vec<u8>,
    /// Byte offset in the buffer where the first data line begins.
    pub data_start: usize,
}

/// Splits `bytes` into its header and the offset of the first data record.
#[must_use]
pub fn split_header(bytes: &[u8]) -> Layout {
    let mut offset = 0;
    while offset < bytes.len() {
        let line_end = memchr(bytes, offset, b'\n').unwrap_or(bytes.len());
        if bytes.get(offset) == Some(&b'#') {
            offset = (line_end + 1).min(bytes.len());
        } else {
            break;
        }
    }
    Layout {
        header: bytes[..offset].to_vec(),
        data_start: offset,
    }
}

/// A parsed data record plus the original FILTER field (not part of the
/// `vlw-core` record, but preserved for faithful output).
pub struct RawItem {
    /// The bi-allelic-or-multi-allelic record (ALT may contain commas).
    pub record: VariantRecord<Raw>,
    /// FILTER field span, carried through for output fidelity.
    pub filter: Bytes,
}

/// Parses a single data line spanning `[start, end)` (newline excluded) into a
/// [`RawItem`]. Returns `None` for blank lines or lines with fewer than the 8
/// mandatory VCF columns.
#[must_use]
pub fn parse_line(bytes: &[u8], start: usize, mut end: usize) -> Option<RawItem> {
    // Trim a trailing CR (Windows line endings) and skip blanks.
    if end > start && bytes[end - 1] == b'\r' {
        end -= 1;
    }
    if end <= start {
        return None;
    }

    // Collect tab field boundaries as absolute offsets.
    let mut fields: Vec<(usize, usize)> = Vec::with_capacity(10);
    let mut field_start = start;
    let mut i = start;
    while i < end {
        if bytes[i] == b'\t' {
            fields.push((field_start, i));
            field_start = i + 1;
        }
        i += 1;
    }
    fields.push((field_start, end));

    if fields.len() < 8 {
        return None; // not a well-formed VCF data line
    }

    let span = |(s, e): (usize, usize)| ByteSpan::new(s, e);
    let text = |(s, e): (usize, usize)| &bytes[s..e];

    let pos: u64 = std::str::from_utf8(text(fields[1])).ok()?.parse().ok()?;
    let qual: Option<f64> = {
        let q = text(fields[5]);
        if q == b"." {
            None
        } else {
            std::str::from_utf8(q).ok()?.parse().ok()
        }
    };

    // FORMAT (col 8) and samples (cols 9..) are optional (sites-only VCFs).
    let format = fields
        .get(8)
        .map_or_else(|| Bytes::owned(&b""[..]), |&f| Bytes::Span(span(f)));
    let samples = if fields.len() > 9 {
        // All sample columns as one span (internal tabs preserved).
        Bytes::Span(ByteSpan::new(fields[9].0, end))
    } else {
        Bytes::owned(&b""[..])
    };

    let record = VariantRecord::<Raw>::new_raw(
        Bytes::Span(span(fields[0])),
        pos,
        Bytes::Span(span(fields[2])),
        Bytes::Span(span(fields[3])),
        Bytes::Span(span(fields[4])),
        qual,
        Bytes::Span(span(fields[7])),
        format,
        samples,
    );
    Some(RawItem {
        record,
        filter: Bytes::Span(span(fields[6])),
    })
}

/// Finds the next occurrence of `needle` in `bytes` at or after `from`.
fn memchr(bytes: &[u8], from: usize, needle: u8) -> Option<usize> {
    bytes[from..]
        .iter()
        .position(|&b| b == needle)
        .map(|p| from + p)
}

/// Returns `(start, end, next)` for the line beginning at `from`: `[start, end)`
/// excludes the newline, and `next` is where the following line begins. Returns
/// `None` once `from` is past the end of `bytes`.
#[must_use]
pub fn next_line(bytes: &[u8], from: usize) -> Option<(usize, usize, usize)> {
    if from >= bytes.len() {
        return None;
    }
    match memchr(bytes, from, b'\n') {
        Some(nl) => Some((from, nl, nl + 1)),
        None => Some((from, bytes.len(), bytes.len())),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &[u8] = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\nchr1\t100\trs1\tA\tG\t50\tPASS\tAF=0.1\tGT\t0/1\n";

    #[test]
    fn splits_header_from_data() {
        let layout = split_header(VCF);
        assert!(layout.header.starts_with(b"##fileformat"));
        assert!(layout.header.ends_with(b"S1\n"));
        assert_eq!(&VCF[layout.data_start..layout.data_start + 4], b"chr1");
    }

    #[test]
    fn parses_a_data_line() {
        let layout = split_header(VCF);
        let end = VCF.len() - 1; // drop trailing newline
        let item = parse_line(VCF, layout.data_start, end).unwrap();
        let rec = &item.record;
        assert_eq!(rec.chrom().resolve(VCF), b"chr1");
        assert_eq!(rec.pos(), 100);
        assert_eq!(rec.id().resolve(VCF), b"rs1");
        assert_eq!(rec.ref_allele().resolve(VCF), b"A");
        assert_eq!(rec.alt_allele().resolve(VCF), b"G");
        assert_eq!(rec.qual(), Some(50.0));
        assert_eq!(item.filter.resolve(VCF), b"PASS");
        assert_eq!(rec.info().resolve(VCF), b"AF=0.1");
        assert_eq!(rec.format().resolve(VCF), b"GT");
        assert_eq!(rec.samples().resolve(VCF), b"0/1");
    }

    #[test]
    fn multiallelic_alt_is_captured_whole() {
        let line = b"chr1\t5\t.\tA\tG,T\t.\t.\t.";
        let item = parse_line(line, 0, line.len()).unwrap();
        assert_eq!(item.record.alt_allele().resolve(line), b"G,T");
    }

    #[test]
    fn rejects_short_lines() {
        assert!(parse_line(b"chr1\t5\tA", 0, 8).is_none());
        assert!(parse_line(b"", 0, 0).is_none());
    }
}
