//! The explicit-window ReferenceContext used by HaplotypeCaller. An
//! immutable reference slice can be shared on every query without copying.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_memory_source_native::ReferenceMemorySource,
    simple_interval::SimpleInterval,
};

pub struct ReferenceContext<'a> {
    dataSource: ReferenceMemorySource<'a>,
    interval: SimpleInterval,
    window: SimpleInterval,
}

impl<'a> ReferenceContext<'a> {
    pub fn new(
        dataSource: ReferenceMemorySource<'a>,
        interval: SimpleInterval,
        window: &SimpleInterval,
    ) -> HtsResult<Self> {
        if !window.contains(Some(&interval)) {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: window {window} does not contain the interval {interval}")));
        }
        // Window containment is checked before trimming to the dictionary.
        let window = Self::trimmedWindow(
            &dataSource,
            interval.getContig(),
            window.getStart(),
            window.getEnd(),
        )?;
        Ok(Self {
            dataSource,
            interval,
            window,
        })
    }

    fn trimmedWindow(
        dataSource: &ReferenceMemorySource<'_>,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<SimpleInterval> {
        let sequence=dataSource.getSequenceDictionary().getSequence(contig).ok_or_else(||Failure(2,format!("Given reference file does not have data at the requested contig({contig})!")))?;
        SimpleInterval::new(
            Some(contig),
            start.max(1),
            end.min(sequence.getSequenceLength()),
        )
        .map_err(|e| Failure(3, e.to_string()))
    }

    pub fn getInterval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getWindow(&self) -> &SimpleInterval {
        &self.window
    }
    pub fn numWindowLeadingBases(&self) -> i32 {
        self.interval.getStart() - self.window.getStart()
    }
    pub fn numWindowTrailingBases(&self) -> i32 {
        self.window.getEnd() - self.interval.getEnd()
    }

    fn query(&self, window: &SimpleInterval) -> HtsResult<&'a [u8]> {
        self.dataSource
            .queryAndPrefetch(
                window.getContig(),
                i64::from(window.getStart()),
                i64::from(window.getEnd()),
            )
            .map(|(_, bases)| bases)
    }
    pub fn getBases(&self) -> HtsResult<&'a [u8]> {
        self.query(&self.window)
    }
    pub fn getBasesForWindow(&self, window: &SimpleInterval) -> HtsResult<&'a [u8]> {
        self.query(&Self::trimmedWindow(
            &self.dataSource,
            window.getContig(),
            window.getStart(),
            window.getEnd(),
        )?)
    }
    pub fn getBasesWithPadding(
        &self,
        windowLeadingBases: i32,
        windowTrailingBases: i32,
    ) -> HtsResult<&'a [u8]> {
        let start = self.window.getStart().wrapping_sub(windowLeadingBases);
        let end = self.window.getEnd().wrapping_add(windowTrailingBases);
        self.query(&Self::trimmedWindow(
            &self.dataSource,
            self.window.getContig(),
            start,
            end,
        )?)
    }
    pub fn getBase(&self) -> HtsResult<u8> {
        let bases = self.getBases()?;
        let index = self.numWindowLeadingBases();
        bases.get(index as usize).copied().ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",bases.len())))
    }
}
