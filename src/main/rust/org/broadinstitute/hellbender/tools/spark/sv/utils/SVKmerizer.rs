//! Iteration over valid windows of a read, in input order.
#![allow(non_snake_case)]

use crate::sv_kmer::{Base, SVKmer};
use std::{borrow::Cow, iter::FusedIterator, slice};

pub(crate) const EXHAUSTED: &str = "Kmerization sequence exhausted.";

/// Java's ASCIICharSequence widens each byte independently, even above 0x7f.
/// Construction borrows the read. Only subSequence makes a separate byte array.
#[derive(Debug)]
pub struct ASCIICharSequence<'a> {
    bytes: Cow<'a, [u8]>,
}

impl<'a> ASCIICharSequence<'a> {
    pub fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes: Cow::Borrowed(bytes),
        }
    }

    pub fn length(&self) -> i32 {
        self.bytes.len() as i32
    }

    pub fn charAt(&self, index: i32) -> Result<u16, String> {
        self.bytes.get(index as usize).copied().map(u16::from).ok_or_else(|| {
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                self.length()
            )
        })
    }

    pub fn subSequence(&self, start: i32, end: i32) -> Result<ASCIICharSequence<'static>, String> {
        // Arrays.copyOfRange checks the signed difference before arraycopy.
        let length = end.wrapping_sub(start);
        if length < 0 {
            return Err(format!(
                "java.lang.IllegalArgumentException: {start} > {end}"
            ));
        }
        if length > i32::MAX - 2 {
            return Err("java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into());
        }
        if start < 0 {
            return Err(format!(
                "java.lang.ArrayIndexOutOfBoundsException: arraycopy: source index {start} out of bounds for byte[{}]",
                self.length()
            ));
        }
        let Some(tail) = self.bytes.get(start as usize..) else {
            let available = self.length() - start;
            return Err(format!(
                "java.lang.ArrayIndexOutOfBoundsException: arraycopy: length {available} is negative"
            ));
        };

        let length = length as usize;
        let mut bytes = Vec::new();
        bytes
            .try_reserve_exact(length)
            .map_err(|_| "java.lang.OutOfMemoryError: Java heap space".to_owned())?;
        bytes.extend_from_slice(&tail[..length.min(tail.len())]);
        // A valid start with end past the last byte leaves a zero-filled tail.
        bytes.resize(length, 0);
        Ok(ASCIICharSequence {
            bytes: Cow::Owned(bytes),
        })
    }

    pub fn toString(&self) -> String {
        self.bytes.iter().copied().map(char::from).collect()
    }
}

impl AsRef<[u8]> for ASCIICharSequence<'_> {
    fn as_ref(&self) -> &[u8] {
        self.bytes.as_ref()
    }
}

/// The byte variant corresponds to ASCIICharSequence. Both variants borrow
/// their input and advance by one Java char at a time.
pub(crate) enum CharSequence<'a> {
    Bytes(slice::Iter<'a, u8>),
    Utf16(slice::Iter<'a, u16>),
}

impl Iterator for CharSequence<'_> {
    // An invalid character still consumes a position in the sequence.
    type Item = Option<Base>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Bytes(bytes) => bytes.next().map(|&b| Base::fromByte(b)),
            Self::Utf16(chars) => chars
                .next()
                .map(|&c| u8::try_from(c).ok().and_then(Base::fromByte)),
        }
    }
}

pub struct SVKmerizer<'a, K: SVKmer> {
    pub(crate) seq: CharSequence<'a>,
    pub(crate) kSize: i32,
    pub(crate) kAdvance: i32,
    pub(crate) nextKmer: Option<K>,
}

impl<'a, K: SVKmer> SVKmerizer<'a, K> {
    pub fn new(seq: &'a [u8], kSize: i32, kSpace: i32, kmer: K) -> Self {
        Self::withSeed(CharSequence::Bytes(seq.iter()), kSize, kSpace, kmer)
    }

    pub fn fromUtf16(seq: &'a [u16], kSize: i32, kSpace: i32, kmer: K) -> Self {
        Self::withSeed(CharSequence::Utf16(seq.iter()), kSize, kSpace, kmer)
    }

    fn withSeed(seq: CharSequence<'a>, kSize: i32, kSpace: i32, kmer: K) -> Self {
        let mut iter = Self::unprimed(seq, kSize, kSpace);
        iter.nextKmer = iter.nextKmer(kmer, 0);
        iter
    }

    /// DUST initializes its trimer counts before scanning the first window.
    pub(crate) fn unprimed(seq: CharSequence<'a>, kSize: i32, kSpace: i32) -> Self {
        Self {
            seq,
            kSize,
            kAdvance: kSize.wrapping_sub(kSpace),
            nextKmer: None,
        }
    }

    pub fn hasNext(&self) -> bool {
        self.nextKmer.is_some()
    }

    pub fn nextOrError(&mut self) -> Result<K, &'static str> {
        self.next().ok_or(EXHAUSTED)
    }

    pub fn toKmer(seq: &'a [u8], kmer: K) -> Result<K, String> {
        Self::new(seq, seq.len() as i32, 1, kmer)
            .next()
            .ok_or_else(|| {
                let text = ASCIICharSequence::new(seq).toString();
                format!("Can't make a SVKmer from '{text}'")
            })
    }

    pub fn toKmerUtf16(seq: &'a [u16], kmer: K) -> Result<K, String> {
        Self::fromUtf16(seq, seq.len() as i32, 1, kmer)
            .next()
            .ok_or_else(|| {
                format!(
                    "Can't make a SVKmer from '{}'",
                    String::from_utf16_lossy(seq)
                )
            })
    }

    pub fn stream(seq: &'a [u8], kSize: i32, kSpace: i32, kmer: K) -> Self {
        Self::new(seq, kSize, kSpace, kmer)
    }

    /// The CharSequence overload consumes Java UTF-16 code units.
    pub fn streamUtf16(seq: &'a [u16], kSize: i32, kSpace: i32, kmer: K) -> Self {
        Self::fromUtf16(seq, kSize, kSpace, kmer)
    }

    pub fn consecutiveUtf16(seq: &'a [u16], kSize: i32, kmer: K) -> Self {
        Self::fromUtf16(seq, kSize, 1, kmer)
    }

    pub fn consecutive(seq: &'a [u8], kSize: i32, kmer: K) -> Self {
        Self::stream(seq, kSize, 1, kmer)
    }

    pub fn canonicalStream(
        seq: &'a [u8],
        kSize: i32,
        kmer: K,
    ) -> impl Iterator<Item = Result<K, &'static str>> + 'a
    where
        K: 'a,
    {
        Self::consecutive(seq, kSize, kmer).map(move |km| km.canonical(kSize))
    }

    fn nextKmer(&mut self, mut tmpKmer: K, mut validBaseCount: i32) -> Option<K> {
        for base in self.seq.by_ref() {
            match base {
                Some(b) => tmpKmer = tmpKmer.successor(b, self.kSize),
                None => validBaseCount = -1,
            }
            validBaseCount = validBaseCount.wrapping_add(1);
            // Equality preserves the original spacing behavior even for a
            // zero stride, or a stride longer than a full window.
            if validBaseCount == self.kSize {
                return Some(tmpKmer);
            }
        }
        None
    }
}

impl<K: SVKmer> Iterator for SVKmerizer<'_, K> {
    type Item = K;

    fn next(&mut self) -> Option<K> {
        let result = self.nextKmer?;
        self.nextKmer = self.nextKmer(result, self.kAdvance);
        Some(result)
    }
}

impl<K: SVKmer> FusedIterator for SVKmerizer<'_, K> {}
