//! Replace bases below the quality threshold, leaving missing qualities alone.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::sam_error, read_transformer::ReadTransformer};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct BaseQualityReadTransformer {
    qualityThreshold: i32,
}
impl Default for BaseQualityReadTransformer {
    fn default() -> Self {
        Self::new(15)
    }
}
impl BaseQualityReadTransformer {
    pub fn new(quality_threshold: i32) -> Self {
        Self {
            qualityThreshold: quality_threshold,
        }
    }
}
impl ReadTransformer for BaseQualityReadTransformer {
    fn apply(&self, read: &mut SAMRecord) -> HtsResult<()> {
        let quals = read
            .tryGetBaseQualities()
            .map_err(sam_error)?
            .unwrap_or_default();
        if quals.len() == read.getReadLength() as usize {
            let mut bases = read
                .tryGetReadBases()
                .map_err(sam_error)?
                .unwrap_or_default()
                .to_vec();
            for (b, &q) in bases.iter_mut().zip(quals) {
                if i32::from(q as i8) < self.qualityThreshold {
                    *b = b'N';
                }
            }
            read.setReadBases(bases);
        }
        Ok(())
    }
}
