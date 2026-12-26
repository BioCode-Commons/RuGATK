#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument, failure::HtsResult,
    matrix_summary_utils::median,
};
use rupicard_jdk::java::lang::math::{exp_f64, round_f64};

const NUMBER_OF_GC_BINS: usize = 101;
const CORRELATION_LENGTH: f64 = 0.02;
const CORRELATION_DECAY_RATE_PER_BIN: f64 = 1. / (CORRELATION_LENGTH * NUMBER_OF_GC_BINS as f64);
const DUMMY_VALUE_NEVER_USED: f64 = 1.;

pub struct GCBiasCorrector {
    gcCorrectionFactors: [f64; NUMBER_OF_GC_BINS],
}

impl GCBiasCorrector {
    fn new(readCounts: &[f64], intervalGCContent: &[f64]) -> HtsResult<Self> {
        if intervalGCContent.is_empty() {
            return Err(illegalArgument("Number of intervals must be positive."));
        }
        if intervalGCContent.len() != readCounts.len() {
            return Err(illegalArgument(
                "Number of intervals in read-counts matrix and GC-content array do not match.",
            ));
        }
        let mut readCountsByGC: [Vec<f64>; NUMBER_OF_GC_BINS] = std::array::from_fn(|_| Vec::new());
        for (&value, &gcContent) in readCounts.iter().zip(intervalGCContent) {
            let index = Self::gcContentToBinIndex(gcContent);
            let group = readCountsByGC
                .get_mut(index)
                .ok_or_else(|| illegalArgument("Invalid GC content."))?;
            group.push(value);
        }
        Ok(Self {
            gcCorrectionFactors: Self::calculateCorrectionFactors(&readCountsByGC),
        })
    }

    pub fn correctGCBias(readCounts: &mut [f64], intervalGCContent: &[f64]) -> HtsResult<()> {
        let l1 = |values: &[f64]| values.iter().fold(0., |sum, x| sum + x.abs());
        let totalCoveragePerSample = l1(readCounts);
        let corrector = Self::new(readCounts, intervalGCContent)?;
        for (value, &gcContent) in readCounts.iter_mut().zip(intervalGCContent) {
            *value = corrector.correctedCoverage(*value, gcContent);
        }
        let sampleNormalizationFactor = totalCoveragePerSample / l1(readCounts);
        for value in readCounts {
            *value *= sampleNormalizationFactor;
        }
        Ok(())
    }

    fn calculateCorrectionFactors(
        readCountsByGC: &[Vec<f64>; NUMBER_OF_GC_BINS],
    ) -> [f64; NUMBER_OF_GC_BINS] {
        let medians = readCountsByGC
            .each_ref()
            .map(|group| Self::medianOrDefault(group));
        // Only the absolute bin distance varies. Preserve ArrayRealVector's
        // left-to-right dot product and L1 accumulation for each row.
        let decay: [f64; NUMBER_OF_GC_BINS] =
            std::array::from_fn(|delta| exp_f64(-(delta as f64) * CORRELATION_DECAY_RATE_PER_BIN));
        std::array::from_fn(|bin| {
            let mut dot = 0.;
            let mut norm = 0.;
            for n in 0..NUMBER_OF_GC_BINS {
                let weight = readCountsByGC[n].len() as f64 * decay[bin.abs_diff(n)];
                dot += weight * medians[n];
                norm += weight.abs();
            }
            1. / (dot / norm)
        })
    }

    fn correctedCoverage(&self, readCount: f64, gcContent: f64) -> f64 {
        self.gcCorrectionFactors[Self::gcContentToBinIndex(gcContent)] * readCount
    }

    fn medianOrDefault(group: &[f64]) -> f64 {
        if group.is_empty() {
            DUMMY_VALUE_NEVER_USED
        } else {
            median(group)
        }
    }

    fn gcContentToBinIndex(gcContent: f64) -> usize {
        round_f64(gcContent * (NUMBER_OF_GC_BINS - 1) as f64) as usize
    }
}
