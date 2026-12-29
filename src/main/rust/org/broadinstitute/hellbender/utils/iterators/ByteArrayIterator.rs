//! Iterate up to an exclusive bound, borrowing bytes or owning a prefetched sequence.
#![allow(non_snake_case)]

use crate::{
    close_at_end_iterator::Cursor,
    failure::{Failure, HtsResult},
    sample_list::SampleListError,
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequence;

enum Bytes<'a> {
    Borrowed(&'a [u8]),
    Prefetched(ReferenceSequence),
}

pub struct ByteArrayIterator<'a> {
    byteArray: Bytes<'a>,
    currentPosition: usize,
    stopIndex: usize,
}

fn argument(message: String) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub(crate) fn validIndex(index: i32, length: i32) -> HtsResult<()> {
    crate::utils::validIndex(index, length)
        .map(|_| ())
        .map_err(|error| match error {
            SampleListError::IllegalArgumentException(message) => argument(message),
            _ => unreachable!("validIndex only throws IllegalArgumentException"),
        })
}

impl<'a> ByteArrayIterator<'a> {
    pub fn new(byteArray: &'a [u8]) -> HtsResult<Self> {
        Ok(Self {
            byteArray: Bytes::Borrowed(byteArray),
            currentPosition: 0,
            stopIndex: Self::length(byteArray)? as usize,
        })
    }

    /// Preserve the returned array without allocating a second copy. The
    /// iterator remains valid after a subsequent query replaces the cache.
    pub(crate) fn prefetched(sequence: ReferenceSequence) -> HtsResult<Self> {
        let stopIndex = Self::length(sequence.getBases())? as usize;
        Ok(Self {
            byteArray: Bytes::Prefetched(sequence),
            currentPosition: 0,
            stopIndex,
        })
    }

    fn length(byteArray: &[u8]) -> HtsResult<i32> {
        i32::try_from(byteArray.len())
            .map_err(|_| argument("byte array length exceeds the signed int range".into()))
    }

    pub fn range(byteArray: &'a [u8], firstIndex: i32, stopIndex: i32) -> HtsResult<Self> {
        let length = Self::length(byteArray)?;
        // Only an empty array may start at its own length.
        if length != 0 || firstIndex != 0 {
            validIndex(firstIndex, length)?;
        }
        if stopIndex > length {
            return Err(argument(format!(
                "stopIndex is {stopIndex} yet we only have {length} bytes."
            )));
        }
        if stopIndex < firstIndex {
            return Err(argument(format!(
                "stopIndex<firstIndex ({stopIndex}<{firstIndex})"
            )));
        }
        Ok(Self {
            byteArray: Bytes::Borrowed(byteArray),
            currentPosition: firstIndex as usize,
            stopIndex: stopIndex as usize,
        })
    }

    pub fn hasNext(&self) -> bool {
        self.currentPosition < self.stopIndex
    }

    pub fn next(&mut self) -> HtsResult<i8> {
        Iterator::next(self).ok_or_else(|| {
            Failure(
                3,
                "java.util.NoSuchElementException: No more elements in byte array".into(),
            )
        })
    }
}

impl Iterator for ByteArrayIterator<'_> {
    type Item = i8;

    fn next(&mut self) -> Option<i8> {
        if !ByteArrayIterator::hasNext(self) {
            return None;
        }
        // Java byte is signed. Preserve all eight bits, including 0x80..=0xff.
        let bytes = match &self.byteArray {
            Bytes::Borrowed(bytes) => *bytes,
            Bytes::Prefetched(sequence) => sequence.getBases(),
        };
        let byte = bytes[self.currentPosition] as i8;
        self.currentPosition += 1;
        Some(byte)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.stopIndex - self.currentPosition;
        (remaining, Some(remaining))
    }
}

impl ExactSizeIterator for ByteArrayIterator<'_> {}
impl std::iter::FusedIterator for ByteArrayIterator<'_> {}

impl Cursor for ByteArrayIterator<'_> {
    type Item = i8;

    fn hasNext(&mut self) -> HtsResult<bool> {
        Ok(ByteArrayIterator::hasNext(self))
    }

    fn next(&mut self) -> HtsResult<i8> {
        ByteArrayIterator::next(self)
    }
}
