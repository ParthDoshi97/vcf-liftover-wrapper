//! Zero-copy references into a shared, memory-mapped input buffer.
//!
//! The streaming pipeline (Phase 5) memory-maps the input VCF and shares it as
//! an `Arc<[u8]>`. Individual record fields are never copied onto the heap;
//! instead every field is described by a [`ByteSpan`] — a pair of offsets into
//! that shared buffer. This keeps per-record memory flat regardless of callset
//! size, which is the whole point of the zero-copy design in the architecture
//! doc.
//!
//! A `ByteSpan` deliberately does **not** carry a reference or lifetime to the
//! backing buffer. It is a plain `Copy` value describing *where* the bytes are,
//! so it can travel freely across the crossbeam channels between pipeline
//! stages. Resolution against the buffer happens explicitly via [`ByteSpan::of`]
//! at the point of use, where the `&[u8]` is available.

/// A half-open `[start, end)` byte range into the shared input buffer.
///
/// Offsets are byte indices, not character indices. `end` must be `>= start`;
/// an empty span (`start == end`) is legal and represents a zero-width field
/// (e.g. an absent QUAL, or the empty-string allele that appears mid-algorithm
/// while normalizing a pure insertion).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ByteSpan {
    start: usize,
    end: usize,
}

impl ByteSpan {
    /// Creates a span covering `[start, end)`.
    ///
    /// # Panics
    /// Panics if `end < start`. A malformed span is a programming error, not a
    /// data error, so it fails loudly rather than silently producing garbage
    /// slices downstream.
    #[inline]
    #[must_use]
    pub fn new(start: usize, end: usize) -> Self {
        assert!(end >= start, "ByteSpan end ({end}) < start ({start})");
        Self { start, end }
    }

    /// An empty span at `offset` (`start == end == offset`).
    #[inline]
    #[must_use]
    pub fn empty_at(offset: usize) -> Self {
        Self {
            start: offset,
            end: offset,
        }
    }

    /// Start offset (inclusive).
    #[inline]
    #[must_use]
    pub fn start(&self) -> usize {
        self.start
    }

    /// End offset (exclusive).
    #[inline]
    #[must_use]
    pub fn end(&self) -> usize {
        self.end
    }

    /// Length in bytes.
    #[inline]
    #[must_use]
    pub fn len(&self) -> usize {
        self.end - self.start
    }

    /// Whether the span covers zero bytes.
    #[inline]
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.start == self.end
    }

    /// Resolves this span against `buffer`, returning the referenced bytes.
    ///
    /// # Panics
    /// Panics if the span is out of bounds for `buffer`. Callers must resolve a
    /// span only against the buffer it was created from.
    #[inline]
    #[must_use]
    pub fn of<'buf>(&self, buffer: &'buf [u8]) -> &'buf [u8] {
        &buffer[self.start..self.end]
    }
}

/// A byte field that is zero-copy until something rewrites it.
///
/// Raw parsing produces [`Bytes::Span`] variants that point into the shared
/// input buffer — no allocation. The normalizer (trimming / left-alignment) and
/// the auditor (REF/ALT swap, reverse-complement) must *change* allele bytes,
/// which the immutable mmap cannot represent; those stages replace the field
/// with an owned [`Bytes::Owned`]. Keeping both in one type means the common
/// case stays allocation-free while rewrites remain expressible.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Bytes {
    /// Lives in the shared input buffer; resolve with the buffer in hand.
    Span(ByteSpan),
    /// Produced by a rewrite; owns its bytes.
    Owned(Box<[u8]>),
}

impl Bytes {
    /// Resolves to the underlying bytes. `Span` variants require the buffer they
    /// were parsed from; `Owned` variants ignore it.
    #[inline]
    #[must_use]
    pub fn resolve<'a>(&'a self, buffer: &'a [u8]) -> &'a [u8] {
        match self {
            Bytes::Span(s) => s.of(buffer),
            Bytes::Owned(b) => b,
        }
    }

    /// Builds an owned field from a byte slice (used by rewriting stages).
    #[inline]
    #[must_use]
    pub fn owned(bytes: impl Into<Box<[u8]>>) -> Self {
        Bytes::Owned(bytes.into())
    }
}

impl From<ByteSpan> for Bytes {
    fn from(span: ByteSpan) -> Self {
        Bytes::Span(span)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_bytes() {
        let buf = b"chr21\t42\tG\tA";
        let span = ByteSpan::new(0, 5);
        assert_eq!(span.of(buf), b"chr21");
        assert_eq!(span.len(), 5);
        assert!(!span.is_empty());
    }

    #[test]
    fn empty_span_is_zero_width() {
        let span = ByteSpan::empty_at(7);
        assert!(span.is_empty());
        assert_eq!(span.len(), 0);
        assert_eq!(span.of(b"whatever"), b"");
    }

    #[test]
    #[should_panic(expected = "end")]
    fn rejects_reversed_bounds() {
        let _ = ByteSpan::new(5, 2);
    }

    #[test]
    fn bytes_span_is_zero_copy_and_owned_is_independent() {
        let buf = b"chr21\t42\tG\tA";
        let borrowed = Bytes::from(ByteSpan::new(9, 10));
        assert_eq!(borrowed.resolve(buf), b"G");

        let rewritten = Bytes::owned(&b"AT"[..]);
        // Owned bytes ignore the buffer entirely.
        assert_eq!(rewritten.resolve(buf), b"AT");
    }
}
