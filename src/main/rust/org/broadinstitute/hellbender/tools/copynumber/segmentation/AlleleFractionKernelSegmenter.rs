//! Single-sample allelic count segmentation.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collection::AllelicCountCollection,
    copy_ratio_collection::CopyRatioCollection,
    failure::HtsResult,
    multisample_multidimensional_kernel_segmenter::MultisampleMultidimensionalKernelSegmenter,
    simple_interval_collection::SimpleIntervalCollection,
};

pub struct AlleleFractionKernelSegmenter {
    segmenter: MultisampleMultidimensionalKernelSegmenter,
}

impl AlleleFractionKernelSegmenter {
    pub fn new(data: &AllelicCountCollection) -> HtsResult<Self> {
        // The unused axis must retain the sequence dictionary and sample name.
        let absent = CopyRatioCollection::new(data.getMetadata().clone(), Vec::new())?;
        let segmenter = MultisampleMultidimensionalKernelSegmenter::new(
            &[absent], std::slice::from_ref(data),
        )?;
        Ok(Self { segmenter })
    }

    pub fn findSegmentation(
        &self, maxNumSegmentsPerChromosome: i32, kernelVariance: f64,
        kernelApproximationDimension: i32, windowSizes: &[i32],
        numChangepointsPenaltyLinearFactor: f64, numChangepointsPenaltyLogLinearFactor: f64,
    ) -> HtsResult<SimpleIntervalCollection> {
        self.segmenter.findSegmentation(
            maxNumSegmentsPerChromosome, 1.0, kernelVariance, 1.0,
            kernelApproximationDimension, windowSizes, numChangepointsPenaltyLinearFactor,
            numChangepointsPenaltyLogLinearFactor,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{allelic_count::AllelicCount, simple_interval::SimpleInterval,
                simple_sample_locatable_metadata::SimpleSampleLocatableMetadata};
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceDictionary, SAMSequenceRecord};

    #[test]
    fn short_chromosomes_preserve_dictionary_order_and_validate_variance() {
        let dict = SAMSequenceDictionary::fromSequences(vec![
            SAMSequenceRecord::new("20", 1000).unwrap(),
            SAMSequenceRecord::new("3", 500).unwrap(),
        ]).unwrap();
        let metadata = SimpleSampleLocatableMetadata::new("sample", dict).unwrap();
        let span = |chr: &str, start, end| SimpleInterval::new(Some(chr), start, end).unwrap();
        let records = [("3", 81), ("20", 21), ("20", 111)].into_iter().map(|(chr, pos)| {
            AllelicCount::fromCounts(Some(std::sync::Arc::new(span(chr, pos, pos))), 11, 9).unwrap()
        }).collect();
        let data = AllelicCountCollection::new(metadata, records).unwrap();
        let single = AlleleFractionKernelSegmenter::new(&data).unwrap();
        for variance in [0.0, 2.5] {
            let result = single.findSegmentation(3, variance, 2, &[2], 1.0, 1.0).unwrap();
            assert_eq!(result.getRecords(), &[span("20",21,111), span("3",81,81)]);
        }
        assert!(single.findSegmentation(3, -0.1, 2, &[2], 1.0, 1.0).is_err());
        assert!(single.findSegmentation(0, 1.0, 2, &[2], 1.0, 1.0).is_err());
    }
}
