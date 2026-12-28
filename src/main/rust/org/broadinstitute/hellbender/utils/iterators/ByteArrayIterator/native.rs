//! Exclusive upper bound, matching ByteArrayIterator.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;

enum Bytes<'a> {
    Slice(&'a [u8]),
    Prefetched(ReferenceSequence),
}

pub struct ByteArrayIterator<'a> {
    byteArray: Bytes<'a>,
    currentPosition: usize,
    stopIndex: usize,
}

pub(crate) fn validIndex(index: i32, len: i32) -> HtsResult<()> {
    crate::utils::validIndex(index, len)
        .map(|_| ())
        .map_err(|e| match e {
            crate::sample_list::SampleListError::IllegalArgumentException(m) => {
                Failure(3, format!("java.lang.IllegalArgumentException: {m}"))
            }
            _ => unreachable!("validIndex can only reject an invalid index"),
        })
}

impl<'a> ByteArrayIterator<'a> {
    pub fn new(bytes: &'a [u8]) -> Self {
        Self { byteArray: Bytes::Slice(bytes), currentPosition: 0, stopIndex: bytes.len() }
    }

    pub(crate) fn prefetched(seq: ReferenceSequence) -> Self {
        Self {
            currentPosition: 0,
            stopIndex: seq.getBases().len(),
            byteArray: Bytes::Prefetched(seq),
        }
    }

    pub fn range(bytes: &'a [u8], firstIndex: i32, stopIndex: i32) -> HtsResult<Self> {
        let length = i32::try_from(bytes.len()).map_err(|_| {
            Failure(3, "java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into())
        })?;
        if length != 0 || firstIndex != 0 {
            validIndex(firstIndex, length)?;
        }
        if stopIndex > length {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: stopIndex is {stopIndex} yet we only have {length} bytes."
            )));
        }
        if stopIndex < firstIndex {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: stopIndex<firstIndex ({stopIndex}<{firstIndex})"
            )));
        }
        Ok(Self {
            byteArray: Bytes::Slice(bytes),
            currentPosition: firstIndex as usize,
            stopIndex: stopIndex as usize,
        })
    }

    pub fn hasNext(&self) -> bool {
        self.currentPosition < self.stopIndex
    }

    /// Java Iterator<Byte>.next() returns a signed byte and throws at EOF.
    pub fn nextByte(&mut self) -> HtsResult<i8> {
        self.next().map(|b| b as i8).ok_or_else(|| Failure(
            3,
            "java.util.NoSuchElementException: No more elements in byte array".into(),
        ))
    }
}

impl Iterator for ByteArrayIterator<'_> {
    type Item = u8;

    fn next(&mut self) -> Option<Self::Item> {
        if !self.hasNext() {
            return None;
        }
        let bytes = match &self.byteArray {
            Bytes::Slice(bytes) => *bytes,
            Bytes::Prefetched(sequence) => sequence.getBases(),
        };
        let b = bytes[self.currentPosition];
        self.currentPosition += 1;
        Some(b)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let n = self.stopIndex - self.currentPosition;
        (n, Some(n))
    }
}

impl ExactSizeIterator for ByteArrayIterator<'_> {}
impl std::iter::FusedIterator for ByteArrayIterator<'_> {}
