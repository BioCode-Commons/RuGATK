//! Quality trimming from the right end, then the left end of the shortened read.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::ClippingOp, clipping_representation::ClippingRepresentation,
    failure::HtsResult, queryname_sam::sam_error, read_clipper_native::ReadClipper,
    read_transformer::ReadTransformer,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct BaseQualityClipReadTransformer {
    qTrimmingThreshold: i32,
}
impl BaseQualityClipReadTransformer {
    pub fn new(trim_thresh: i32) -> Self {
        Self {
            qTrimmingThreshold: trim_thresh,
        }
    }

    fn clipPoint(&self, quals: &[u8], indices: impl Iterator<Item = usize>) -> i32 {
        let (mut clipSum, mut lastMax, mut clipPoint) = (0i32, -1, -1);
        for i in indices {
            clipSum = clipSum.wrapping_add(
                self.qTrimmingThreshold
                    .wrapping_sub(i32::from(quals[i] as i8)),
            );
            if clipSum >= 0 && clipSum >= lastMax {
                lastMax = clipSum;
                clipPoint = i as i32;
            }
        }
        clipPoint
    }
    pub fn getRightClipPoint(&self, quals: &[u8]) -> i32 {
        self.clipPoint(quals, (0..quals.len()).rev())
    }
    pub fn getLeftClipPoint(&self, quals: &[u8]) -> i32 {
        self.clipPoint(quals, 0..quals.len())
    }
    fn clipReadRightEnd(&self, read: &mut SAMRecord, clipper: &mut ReadClipper) -> HtsResult<()> {
        let start = self.getRightClipPoint(
            read.tryGetBaseQualities()
                .map_err(sam_error)?
                .unwrap_or_default(),
        );
        if start != -1 {
            clipper.addOp(ClippingOp {
                start,
                stop: read.getReadLength(),
            });
            clipper.clipRead(read, ClippingRepresentation::HARDCLIP_BASES, false, false)?;
        }
        Ok(())
    }
    fn clipReadLeftEnd(&self, read: &mut SAMRecord, clipper: &mut ReadClipper) -> HtsResult<()> {
        let stop = self.getLeftClipPoint(
            read.tryGetBaseQualities()
                .map_err(sam_error)?
                .unwrap_or_default(),
        );
        if stop != -1 {
            clipper.addOp(ClippingOp { start: 0, stop });
            clipper.clipRead(read, ClippingRepresentation::HARDCLIP_BASES, false, false)?;
        }
        Ok(())
    }
}
impl ReadTransformer for BaseQualityClipReadTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let mut clipper = ReadClipper::default();
        self.clipReadRightEnd(read, &mut clipper)?;
        self.clipReadLeftEnd(read, &mut clipper)
    }
}
