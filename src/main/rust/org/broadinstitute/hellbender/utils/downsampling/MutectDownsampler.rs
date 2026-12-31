//! Coordinate-stride sampling for Mutect2. The caller owns the GATK random
//! stream and passes it through all operations that can finalize a stride.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    reservoir_downsampler_native::ReservoirDownsampler,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::util::random::Random;
use std::borrow::Borrow;
const SUSPICIOUS_MAPPING_QUALITY: i32 = 50;

pub struct MutectDownsampler<R = SAMRecord> {
    suspiciousReadCount: i32,
    maxSuspiciousReadsPerStride: i32,
    rejectAllReadsInStride: bool,
    stride: i32,
    maxCoverage: i32,
    pendingReads: Vec<R>,
    finalizedReads: Vec<R>,
    firstContig: String,
    firstStart: Option<i32>,
}

fn readHasNoAssignedPosition(read: &SAMRecord) -> bool {
    // Unmapped reads with an assigned position still participate.
    read.getReferenceName() == "*" || read.getAlignmentStart() == 0
}

impl<R: Borrow<SAMRecord>> MutectDownsampler<R> {
    pub fn new(
        maxReadsPerAlignmentStart: i32,
        maxSuspiciousReadsPerAlignmentStart: i32,
        stride: i32,
    ) -> HtsResult<Self> {
        if stride <= 0 {
            return Err(illegalArgument("stride must be > 0"));
        }
        let cap = |limit: i32| {
            if limit <= 0 {
                i32::MAX
            } else {
                limit.wrapping_mul(stride)
            }
        };
        Ok(Self {
            suspiciousReadCount: 0,
            maxSuspiciousReadsPerStride: cap(maxSuspiciousReadsPerAlignmentStart),
            rejectAllReadsInStride: false,
            stride,
            maxCoverage: cap(maxReadsPerAlignmentStart),
            pendingReads: Vec::new(),
            finalizedReads: Vec::new(),
            firstContig: String::new(),
            firstStart: None,
        })
    }

    pub fn submit(&mut self, newRead: R, random: &mut Random) -> HtsResult<()> {
        let read = newRead.borrow();
        if readHasNoAssignedPosition(read) {
            self.finalizedReads.push(newRead);
            return Ok(());
        }
        self.handlePositionalChange(read, random)?;
        if self.rejectAllReadsInStride {
            return Ok(());
        }
        if read.getMappingQuality() <= SUSPICIOUS_MAPPING_QUALITY {
            self.suspiciousReadCount = self.suspiciousReadCount.wrapping_add(1);
        }
        self.rejectAllReadsInStride = self.suspiciousReadCount >= self.maxSuspiciousReadsPerStride;
        self.pendingReads.push(newRead);
        Ok(())
    }

    fn handlePositionalChange(&mut self, read: &SAMRecord, random: &mut Random) -> HtsResult<()> {
        if let Some(start) = self.firstStart {
            if read.getReferenceName() == self.firstContig
                && read.getAlignmentStart() < start.wrapping_add(self.stride)
            {
                return Ok(());
            }
            self.finalizePendingReads(random)?;
            self.rejectAllReadsInStride = false;
            self.suspiciousReadCount = 0;
        }
        self.firstStart = Some(read.getAlignmentStart());
        if read.getReferenceName() != self.firstContig {
            self.firstContig.clear();
            self.firstContig.push_str(read.getReferenceName());
        }
        Ok(())
    }

    fn finalizePendingReads(&mut self, random: &mut Random) -> HtsResult<()> {
        if self.rejectAllReadsInStride {
            self.pendingReads.clear();
        } else if self.pendingReads.len() as i32 <= self.maxCoverage {
            self.finalizedReads.append(&mut self.pendingReads);
        } else {
            if self.maxCoverage <= 0 {
                return Err(illegalArgument(
                    "Cannot do reservoir downsampling with a sample size <= 0",
                ));
            }
            let mut reservoir = ReservoirDownsampler::new(self.maxCoverage);
            for item in self.pendingReads.drain(..) {
                if item.borrow().getMappingQuality() > SUSPICIOUS_MAPPING_QUALITY {
                    reservoir.submit(item, random)?;
                }
            }
            let from = self.finalizedReads.len();
            self.finalizedReads
                .extend(reservoir.consumeFinalizedItems());
            if self.stride > 1 {
                self.finalizedReads[from..].sort_by_key(|r| r.borrow().getAlignmentStart());
            }
        }
        Ok(())
    }

    pub fn hasFinalizedItems(&self) -> bool {
        !self.finalizedReads.is_empty()
    }
    pub fn hasPendingItems(&self) -> bool {
        !self.pendingReads.is_empty()
    }
    pub fn peekFinalized(&self) -> Option<&R> {
        self.finalizedReads.first()
    }
    pub fn peekPending(&self) -> Option<&R> {
        self.pendingReads.first()
    }
    pub fn consumeFinalizedItems(&mut self) -> Vec<R> {
        self.finalizedReads
            .sort_by_key(|r| r.borrow().getAlignmentStart());
        std::mem::take(&mut self.finalizedReads)
    }
    pub fn size(&self) -> i32 {
        (self.finalizedReads.len() as i32).wrapping_add(self.pendingReads.len() as i32)
    }
    pub fn signalEndOfInput(&mut self, random: &mut Random) -> HtsResult<()> {
        self.finalizePendingReads(random)
    }
    pub fn clearItems(&mut self) {
        self.pendingReads.clear();
        self.finalizedReads.clear();
        self.firstStart = None;
        self.rejectAllReadsInStride = false;
        self.suspiciousReadCount = 0;
    }
    pub fn requiresCoordinateSortOrder(&self) -> bool {
        true
    }
    pub fn signalNoMoreReadsBefore(
        &mut self,
        read: &SAMRecord,
        random: &mut Random,
    ) -> HtsResult<()> {
        if readHasNoAssignedPosition(read) {
            return Ok(());
        }
        self.handlePositionalChange(read, random)
    }
    // The Java class does not forward its internal reservoir's statistics.
    pub fn getNumberOfDiscardedItems(&self) -> i32 {
        0
    }
    pub fn resetStats(&mut self) {}
}

// The final stride can also require reservoir sampling. Borrow the shared RNG
// separately at submission and end of input, never while the caller is scoring.
impl<R: Borrow<SAMRecord>> crate::push_pull_transformer_native::PushPullTransformer<R, ()>
    for MutectDownsampler<R>
{
    fn submit(&mut self, read: R, _: &mut ()) -> HtsResult<()> {
        crate::utils::withRandomGenerator(|rng| self.submit(read, rng))
    }
    fn signalEndOfInput(&mut self) -> HtsResult<()> {
        crate::utils::withRandomGenerator(|rng| self.signalEndOfInput(rng))
    }
    fn hasFinalizedItems(&self) -> bool {
        self.hasFinalizedItems()
    }
    fn consumeFinalizedItems(&mut self) -> Vec<R> {
        self.consumeFinalizedItems()
    }
}
