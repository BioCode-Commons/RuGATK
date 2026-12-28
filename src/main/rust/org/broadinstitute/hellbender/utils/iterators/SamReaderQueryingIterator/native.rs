//! SamReaderQueryingIterator for a single query over the padded intervals
//! of a local assembly shard. The reader is borrowed until this query ends.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::{
    util::CloseableIterator, SAMRecord, SamReadIterator, SamReaderError,
};

pub(super) struct SamReaderQueryingIterator<'r> {
    currentIterator: SamReadIterator<'r>,
    nextRecord: Option<SAMRecord>,
    intervalQueryPerformed: bool,
}

impl<'r> SamReaderQueryingIterator<'r> {
    pub(super) fn new(
        mut records: SamReadIterator<'r>,
        bounded: bool,
    ) -> Result<Self, SamReaderError> {
        // A shard normally has at least one interval. ReadsPathDataSource
        // returns the ordinary iterator directly when the list is empty.
        let nextRecord = if bounded {
            records.next().transpose()?
        } else {
            None
        };
        Ok(Self { currentIterator: records, nextRecord, intervalQueryPerformed: bounded })
    }
}

impl Iterator for SamReaderQueryingIterator<'_> {
    type Item = Result<SAMRecord, SamReaderError>;
    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if !self.intervalQueryPerformed {
            return self.currentIterator.next();
        }
        let current = self.nextRecord.take()?;
        // Java loads the following record before handing this one to the
        // merge or the pre-filter transformer, even when that load fails.
        match self.currentIterator.next().transpose() {
            Ok(next) => {
                self.nextRecord = next;
                Some(Ok(current))
            }
            Err(e) => Some(Err(e)),
        }
    }
}
impl CloseableIterator for SamReaderQueryingIterator<'_> {
    fn hasNext(&mut self) -> bool {
        if self.intervalQueryPerformed {
            self.nextRecord.is_some()
        } else {
            self.currentIterator.hasNext()
        }
    }

    fn close(&mut self) {
        self.nextRecord = None;
        self.currentIterator.close();
    }
}
impl Drop for SamReaderQueryingIterator<'_> {
    fn drop(&mut self) {
        self.close();
    }
}
