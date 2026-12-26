#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, simple_count_collection::SimpleCountCollection,
    simple_interval::SimpleInterval, svd_denoised_copy_ratio_result::SVDDenoisedCopyRatioResult,
    svd_denoising_utils,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub trait SVDReadCountPanelOfNormals {
    fn getVersion(&self) -> HtsResult<f64>;
    fn getNumEigensamples(&self) -> HtsResult<usize>;
    fn getSequenceDictionary(&self) -> HtsResult<&SAMSequenceDictionary>;
    fn getOriginalReadCounts(&self) -> HtsResult<Vec<Vec<f64>>>;
    fn getOriginalIntervals(&self) -> HtsResult<&[SimpleInterval]>;
    fn getOriginalIntervalGCContent(&self) -> HtsResult<Option<Vec<f64>>>;
    fn getPanelIntervals(&self) -> HtsResult<&[SimpleInterval]>;
    fn getPanelIntervalFractionalMedians(&self) -> HtsResult<Vec<f64>>;
    fn getSingularValues(&self) -> HtsResult<Vec<f64>>;
    fn getEigensampleVectors(&self) -> HtsResult<Vec<Vec<f64>>>;

    fn denoise(
        &self,
        readCounts: &SimpleCountCollection,
        numEigensamples: usize,
    ) -> HtsResult<SVDDenoisedCopyRatioResult> {
        svd_denoising_utils::denoise(self, readCounts, numEigensamples)
    }
}
