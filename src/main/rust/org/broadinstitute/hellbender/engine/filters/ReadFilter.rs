//! ReadFilter.fromList for local read walkers and Spark read sources.
//! The AND tree is stored as a slice. Header initialization runs once,
//! while tests stop at the first rejection and keep the caller's counters.
#![allow(non_snake_case)]
use super::{Filter, HtsResult, Predicate, SAMRecord, SAMSequenceDictionary};

pub(crate) trait Element {
    fn setHeader(&mut self) -> HtsResult<()>;
    fn test(&mut self, read: &SAMRecord, dictionary: &SAMSequenceDictionary) -> HtsResult<bool>;
}

#[inline]
fn testDelegate(
    filter: &Filter<'_>,
    inverted: bool,
    read: &SAMRecord,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<bool> {
    // ReadFilterNegate only forwards test, not setHeader. The delegate's
    // header availability is therefore distinct from the outer predicate's.
    let result = filter.test(read, dictionary, inverted)?;
    Ok(if inverted { !result } else { result })
}

impl Element for (Filter<'_>, bool) {
    fn setHeader(&mut self) -> HtsResult<()> {
        self.0.set_header(self.1)
    }
    #[inline]
    fn test(&mut self, read: &SAMRecord, dictionary: &SAMSequenceDictionary) -> HtsResult<bool> {
        testDelegate(&self.0, self.1, read, dictionary)
    }
}

impl Element for Predicate<'_> {
    fn setHeader(&mut self) -> HtsResult<()> {
        self.filter.set_header(self.inverted)
    }
    #[inline]
    fn test(&mut self, read: &SAMRecord, dictionary: &SAMSequenceDictionary) -> HtsResult<bool> {
        let passed = testDelegate(&self.filter, self.inverted, read, dictionary)?;
        if !passed {
            self.rejected += 1;
        }
        Ok(passed)
    }
}

pub(crate) struct ReadFilter<'a, T> {
    readFilters: &'a mut [T],
    dictionary: &'a SAMSequenceDictionary,
}

impl<'a, T: Element> ReadFilter<'a, T> {
    pub(crate) fn fromList(
        readFilters: &'a mut [T],
        dictionary: &'a SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        for f in &mut *readFilters {
            f.setHeader()?;
        }
        Ok(Self {
            readFilters,
            dictionary,
        })
    }

    #[inline]
    pub(crate) fn test(&mut self, read: &SAMRecord) -> HtsResult<bool> {
        for f in &mut *self.readFilters {
            if !f.test(read, self.dictionary)? {
                return Ok(false);
            }
        }
        // Includes the ALLOW_ALL_READS identity for an empty list.
        Ok(true)
    }
}
