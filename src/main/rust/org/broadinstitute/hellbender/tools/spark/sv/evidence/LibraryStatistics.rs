//! Derived per-library coverage and template-size statistics.
#![allow(non_snake_case)]
use crate::spark_int_histogram::CDF;

pub(crate) struct LibraryStatistics {
    pub(crate) fragmentSizeCDF: CDF,
    pub(crate) median: i32,
    pub(crate) negativeMAD: f32,
    pub(crate) positiveMAD: f32,
    pub(crate) coverage: f32,
    pub(crate) meanBaseQuality: f32,
    pub(crate) nReads: i64,
    pub(crate) readStartFrequency: f32,
}
impl LibraryStatistics {
    pub(crate) fn getMaxNonOutlierFragmentSize(&self) -> i32 {
        self.fragmentSizeCDF.popStat(0.90)
    }
    pub(crate) fn getZishScore(&self, fragmentSize: i32) -> crate::failure::HtsResult<f32> {
        if fragmentSize < 0 {
            return Err(crate::failure::Failure(
                3,
                "org.broadinstitute.hellbender.exceptions.GATKException: negative fragment size"
                    .into(),
            ));
        }
        let diff = fragmentSize - self.median;
        Ok(if diff == 0 {
            0.0
        } else if diff > 0 {
            diff as f32 / self.positiveMAD
        } else {
            diff as f32 / self.negativeMAD
        })
    }
    pub(crate) fn new(
        fragmentSizeCDF: CDF,
        nBases: i64,
        nReads: i64,
        totalBaseQuality: i64,
        nRefBases: i64,
    ) -> Self {
        let median = fragmentSizeCDF.median();
        let negativeMAD = fragmentSizeCDF.leftMedianDeviation(median) as f32;
        let positiveMAD = fragmentSizeCDF.rightMedianDeviation(median) as f32;
        Self {
            fragmentSizeCDF,
            median,
            negativeMAD,
            positiveMAD,
            coverage: nBases as f32 / nRefBases as f32,
            meanBaseQuality: totalBaseQuality as f32 / nBases as f32,
            nReads,
            readStartFrequency: nReads as f32 / nRefBases as f32,
        }
    }
}
