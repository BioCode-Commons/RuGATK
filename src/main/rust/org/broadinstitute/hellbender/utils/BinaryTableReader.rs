//! Sequential binary table input. Records are prefetched exactly once.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, queryname_sam::exception};
use std::io::{self, Read};

pub(crate) enum ReadError {
    Io(io::Error),
    Invalid(Failure),
}
impl From<io::Error> for ReadError {
    fn from(error: io::Error) -> Self { Self::Io(error) }
}
impl From<Failure> for ReadError {
    fn from(error: Failure) -> Self { Self::Invalid(error) }
}

pub(crate) trait BinaryRecordReader {
    type Record;
    fn readRecord(&mut self, input: &mut impl Read) -> Result<Option<Self::Record>, ReadError>;
}

pub(crate) struct BinaryTableReader<I, R: BinaryRecordReader> {
    dtInput: Option<I>,
    reader: R,
    next: Option<R::Record>,
}
impl<I: Read, R: BinaryRecordReader> BinaryTableReader<I, R> {
    pub(crate) fn new(input: I, reader: R) -> HtsResult<Self> {
        let mut table = Self { dtInput: Some(input), reader, next: None };
        table.next = table.readNextRecord()?;
        Ok(table)
    }

    pub(crate) fn emptyReader(reader: R) -> Self {
        Self { dtInput: None, reader, next: None }
    }

    fn readNextRecord(&mut self) -> HtsResult<Option<R::Record>> {
        let Some(input) = &mut self.dtInput else {
            return Ok(None);
        };
        match self.reader.readRecord(input) {
            Ok(record) => Ok(record),
            // Java's DataInputStream throws EOFException even if only a
            // prefix of the final record was present. No partial row escapes.
            Err(ReadError::Io(e)) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(None),
            Err(ReadError::Io(e)) => Err(exception("java.io.UncheckedIOException", e)),
            Err(ReadError::Invalid(e)) => Err(e),
        }
    }

    pub(crate) fn hasNext(&self) -> bool {
        self.next.is_some()
    }
}

impl<I: Read, R: BinaryRecordReader> Iterator for BinaryTableReader<I, R> {
    type Item = HtsResult<R::Record>;

    fn size_hint(&self) -> (usize, Option<usize>) {
        if self.hasNext() { (1, None) } else { (0, Some(0)) }
    }

    fn next(&mut self) -> Option<Self::Item> {
        let record = self.next.take()?;
        match self.readNextRecord() {
            Ok(next) => {
                self.next = next;
                Some(Ok(record))
            }
            Err(e) => Some(Err(e)),
        }
    }
}
