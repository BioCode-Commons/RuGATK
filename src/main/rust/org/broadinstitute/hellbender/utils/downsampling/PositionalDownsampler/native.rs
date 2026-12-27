//! The Spark iterator borrows its generator for a shard. Assembly callers
//! lend the same generator to sampling and annotation in encounter order.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::util::random::Random;
pub(crate) use shared::commonToString;

pub struct PositionalDownsampler<'a> {
    random: &'a mut Random,
    inner: shared::PositionalDownsampler<'a, &'a SAMRecord>,
}
impl<'a> PositionalDownsampler<'a> {
    pub fn new(
        targetCoverage: i32,
        header: &'a SAMFileHeader,
        random: &'a mut Random,
    ) -> HtsResult<Self> {
        Ok(Self {
            random,
            inner: shared::PositionalDownsampler::new(targetCoverage, header, false)?,
        })
    }
    pub fn submit(&mut self, newRead: &'a SAMRecord) -> HtsResult<()> {
        self.inner.submit(newRead, self.random).map(|_| ())
    }
    pub fn signalEndOfInput(&mut self) -> HtsResult<()> {
        self.inner.signalEndOfInput()
    }
    pub fn consumeFinalizedItems(
        &mut self,
    ) -> std::collections::vec_deque::Drain<'_, &'a SAMRecord> {
        self.inner.finalizedReads.drain(..)
    }
    pub(crate) fn nextFinalized(&mut self) -> Option<&'a SAMRecord> {
        self.inner.finalizedReads.pop_front()
    }
}
pub mod shared {
    //! Per-alignment-start downsampling on native SAM records.
    #![allow(non_snake_case)]
    use crate::{
        failure::{Failure, HtsResult},
        queryname_sam::exception,
        reservoir_downsampler_native::ReservoirDownsampler,
    };
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
    use rupicard_jdk::java::{lang::j_str::JStr, util::random::Random};
    use std::borrow::Borrow;

    fn readHasNoAssignedPosition(read: &SAMRecord) -> bool {
        read.getReferenceName() == "*" || read.getAlignmentStart() == 0
    }

    pub(crate) fn commonToString(read: &SAMRecord) -> HtsResult<String> {
        let name = read.getReadName().unwrap_or("null");
        if read.getReadUnmappedFlag()
            || readHasNoAssignedPosition(read)
            || read
                .getCigar()
                .map_err(|e| exception(e.className(), e))?
                .isEmpty()
        {
            return Ok(format!("{name} UNMAPPED"));
        }
        let end = read
            .getAlignmentEnd()
            .map_err(|e| exception(e.className(), e))?;
        Ok(format!(
            "{name} {}:{}-{end}",
            read.getReferenceName(),
            read.getAlignmentStart()
        ))
    }

    /// Use borrowed records or shared handles. The previous read is retained
    /// even if it lost the draw and is no longer in the reservoir.
    pub struct PositionalDownsampler<'h, R> {
        reservoir: ReservoirDownsampler<R>,
        header: &'h SAMFileHeader,
        nonRandomDownsamplingMode: bool,
        previousRead: Option<R>,
        pub(super) finalizedReads: std::collections::VecDeque<R>,
        numDiscardedItems: i32,
    }

    impl<'h, R: Borrow<SAMRecord> + Clone> PositionalDownsampler<'h, R> {
        pub fn new(
            targetCoverage: i32,
            header: &'h SAMFileHeader,
            nonRandomDownsamplingMode: bool,
        ) -> HtsResult<Self> {
            if targetCoverage <= 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "targetCoverage must be > 0",
                ));
            }
            Ok(Self {
                reservoir: ReservoirDownsampler::new(targetCoverage),
                header,
                nonRandomDownsamplingMode,
                previousRead: None,
                finalizedReads: std::collections::VecDeque::new(),
                numDiscardedItems: 0,
            })
        }

        /// The caller owns the invocation's JDK stream. A replacement attempt
        /// returns (total eligible reads at this position, selected slot).
        pub fn submit(&mut self, newRead: R, random: &mut Random) -> HtsResult<Option<(i32, i32)>> {
            self.handlePositionalChange(newRead.borrow())?;
            let result = if readHasNoAssignedPosition(newRead.borrow()) {
                self.finalizedReads.push_back(newRead.clone());
                None
            } else {
                let deterministic = self.nonRandomDownsamplingMode;
                let result=self.reservoir.submitWithReplacement(newRead.clone(),|item,total|{
                if deterministic{
                    let name=item.borrow().getReadName().ok_or_else(||exception("java.lang.NullPointerException",
                        "Cannot invoke \"String.hashCode()\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getName()\" is null"))?;
                    Ok(JStr::from(name).hashCode().wrapping_abs()%total)
                }else{
                    random.nextIntBounded(total).map_err(|e|Failure(3,e.to_string()))
                }
            })?;
                if result.is_some() {
                    self.numDiscardedItems = self.numDiscardedItems.wrapping_add(1);
                }
                result
            };
            self.previousRead = Some(newRead);
            Ok(result)
        }
        fn handlePositionalChange(&mut self, newRead: &SAMRecord) -> HtsResult<()> {
            if let Some(prev) = &self.previousRead {
                let previous = prev.borrow();
                let diff = crate::read_coordinate_comparator_native::compareCoordinates(
                    previous,
                    newRead,
                    self.header,
                );
                // Cross-contig comparison returns the actual index difference.
                if diff == 1 {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        format!(
                            "Reads must be coordinate sorted (earlier {} later {})",
                            commonToString(previous)?,
                            commonToString(newRead)?
                        ),
                    ));
                }
                if diff != 0 {
                    self.finalizeReservoir(true)?;
                }
            }
            Ok(())
        }
        fn finalizeReservoir(&mut self, expectFinalizedItems: bool) -> HtsResult<()> {
            if expectFinalizedItems && self.reservoir.size() == 0 {
                return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException",
                "Expected downsampled items to be present when none are"));
            }
            self.finalizedReads
                .extend(self.reservoir.consumeFinalizedItems());
            self.previousRead = None;
            Ok(())
        }
        pub fn hasFinalizedItems(&self) -> bool {
            !self.finalizedReads.is_empty()
        }
        pub fn consumeFinalizedItems(&mut self) -> Vec<R> {
            std::mem::take(&mut self.finalizedReads).into()
        }
        pub fn hasPendingItems(&self) -> bool {
            self.reservoir.size() != 0
        }
        pub fn peekFinalized(&self) -> Option<&R> {
            self.finalizedReads.front()
        }
        pub fn peekPending(&self) -> Option<&R> {
            self.reservoir.peekPending()
        }
        pub fn size(&self) -> i32 {
            (self.finalizedReads.len() as i32).wrapping_add(self.reservoir.size() as i32)
        }
        pub fn signalEndOfInput(&mut self) -> HtsResult<()> {
            self.finalizeReservoir(false)
        }
        pub fn clearItems(&mut self) {
            drop(self.reservoir.consumeFinalizedItems());
            self.finalizedReads.clear();
            self.previousRead = None;
        }
        pub fn requiresCoordinateSortOrder(&self) -> bool {
            true
        }
        pub fn signalNoMoreReadsBefore(&mut self, read: &SAMRecord) -> HtsResult<()> {
            self.handlePositionalChange(read)
        }
        pub fn getNumberOfDiscardedItems(&self) -> i32 {
            self.numDiscardedItems
        }
        pub fn resetStats(&mut self) {
            self.numDiscardedItems = 0;
        }
    }
}
