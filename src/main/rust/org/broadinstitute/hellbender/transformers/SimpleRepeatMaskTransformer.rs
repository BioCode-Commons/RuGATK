//! Sliding counts use signed Java bytes. All windows see the unmasked sequence.
#![allow(non_snake_case)]
use crate::{
    clipping_op_native::{emptyRead, ClippingOp},
    clipping_representation::ClippingRepresentation,
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_transformer::ReadTransformer,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct SimpleRepeatMaskTransformer {
    windowSize: i32,
    threshAT: i32,
    threshGC: i32,
}
impl SimpleRepeatMaskTransformer {
    pub fn new(threshAT: i32, threshGC: i32, windowSize: i32) -> HtsResult<Self> {
        for (name, limit) in [("AT", threshAT), ("GC", threshGC)] {
            if limit > windowSize {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "SimpleRepeatMaskTransformer threshold {name} greater than window size."
                    ),
                ));
            }
        }
        Ok(Self {
            windowSize,
            threshAT,
            threshGC,
        })
    }
    fn isSimpleRepeat(&self, baseCounts: &[i8; 255]) -> bool {
        let count = |b: u8| i32::from(baseCounts[b as usize]);
        let countN = count(b'N') + count(b'n');
        let countATN = count(b'A') + count(b'a') + count(b'T') + count(b't') + countN;
        let countGCN = count(b'G') + count(b'g') + count(b'C') + count(b'c') + countN;
        countATN >= self.threshAT || countGCN >= self.threshGC
    }
    fn maskRead(clipper: &mut ReadClipper, maskStart: usize, maskEnd: usize) {
        clipper.addOp(ClippingOp {
            start: maskStart as i32,
            stop: maskEnd as i32 - 1,
        });
    }
}
impl ReadTransformer for SimpleRepeatMaskTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let originalBases = read
            .tryGetReadBases()
            .map_err(sam_error)?
            .unwrap_or_default();
        let bounds = |i: i32, len: usize| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {i} out of bounds for length {len}"),
            )
        };
        let index = |b: u8| {
            if b > 127 {
                Err(bounds(i32::from(b as i8), 255))
            } else {
                Ok(b as usize)
            }
        };
        if self.windowSize < 0 {
            if originalBases.is_empty() {
                return Err(bounds(0, 0));
            }
            index(originalBases[0])?;
            return Err(bounds(self.windowSize, originalBases.len()));
        }
        let mut baseCounts = [0i8; 255];
        let mut windowStart = 0;
        let mut windowEnd = (self.windowSize as usize).min(originalBases.len());
        for &b in &originalBases[..windowEnd] {
            let i = index(b)?;
            baseCounts[i] = baseCounts[i].wrapping_add(1);
        }
        let mut maskStart = 0;
        let mut maskEnd = if self.isSimpleRepeat(&baseCounts) {
            windowEnd
        } else {
            0
        };
        let mut clipper = ReadClipper::default();
        while windowEnd < originalBases.len() {
            let old = index(originalBases[windowStart])?;
            baseCounts[old] = baseCounts[old].wrapping_sub(1);
            windowStart += 1;
            let new = index(originalBases[windowEnd])?;
            baseCounts[new] = baseCounts[new].wrapping_add(1);
            windowEnd += 1;
            if self.isSimpleRepeat(&baseCounts) {
                if windowEnd == maskEnd + 1 {
                    maskEnd += 1;
                } else {
                    Self::maskRead(&mut clipper, maskStart, maskEnd);
                    maskStart = windowStart;
                    maskEnd = windowEnd;
                }
            }
        }
        Self::maskRead(&mut clipper, maskStart, maskEnd);
        clipper.clipRead(read, ClippingRepresentation::WRITE_NS_Q0S, false, false)?;
        if read.getReadLength() == 0 {
            emptyRead(read)?;
        }
        Ok(())
    }
}
