//! The native ReadsDataSource carries the owned SAMRecord as the read.
//! Move the record out of the reader without cloning its payload or header.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SamReadIterator, SamReaderError};

pub struct SAMRecordToReadIterator<'a> {
    samIterator: SamReadIterator<'a>,
    preserveReaderExceptions: bool,
}

impl<'a> SAMRecordToReadIterator<'a> {
    pub fn new(samIterator: SamReadIterator<'a>) -> Self {
        Self { samIterator, preserveReaderExceptions: true }
    }

    pub(super) fn open(
        result: Result<SamReadIterator<'a>, SamReaderError>,
        preserveReaderExceptions: bool,
    ) -> HtsResult<Self> {
        let samIterator = result.map_err(|err| {
            if preserveReaderExceptions { crate::queryname_sam::reader_error(err) } else { user(err) }
        })?;
        Ok(Self { samIterator, preserveReaderExceptions })
    }

    pub fn hasNext(&mut self) -> bool {
        self.samIterator.hasNext()
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }

    pub(super) fn close(&mut self) {
        self.samIterator.close();
    }
}

impl Iterator for SAMRecordToReadIterator<'_> {
    type Item = HtsResult<SAMRecord>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        self.samIterator.next().map(|read| read.map_err(|err| {
            if self.preserveReaderExceptions {
                crate::queryname_sam::reader_error(err)
            } else {
                Failure(3, err.to_string())
            }
        }))
    }
}

impl crate::close_at_end_iterator::Cursor for SAMRecordToReadIterator<'_> {
    type Item = SAMRecord;

    fn hasNext(&mut self) -> HtsResult<bool> {
        Ok(SAMRecordToReadIterator::hasNext(self))
    }

    fn next(&mut self) -> HtsResult<SAMRecord> {
        Iterator::next(self)
            .unwrap_or_else(|| Err(Failure(3, "java.util.NoSuchElementException".into())))
    }
}
