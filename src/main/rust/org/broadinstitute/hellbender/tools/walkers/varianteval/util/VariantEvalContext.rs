//! A borrowed view of the tracks at a single start, shared by all sample groups.
use super::{interval_stratification::Source, HtsResult, VC};

pub(super) struct VariantEvalContext<'a> {
    pub referenceContext: &'a [u8],
    pub variantMap: &'a [Vec<VC>],
    pub featureContext: Option<&'a mut (dyn Source + 'static)>,
    pub sampleNames: &'a [String],
}

impl<'a> VariantEvalContext<'a> {
    pub fn getReferenceContext(&self) -> &'a [u8] {
        self.referenceContext
    }

    // Input indices are assigned once when the FeatureInput list is constructed.
    pub fn getVariantsForFeature(&self, index: usize) -> &'a [VC] {
        self.variantMap.get(index).map_or(&[], Vec::as_slice)
    }

    pub fn getSampleNamesForEvaluation(&self) -> &'a [String] {
        self.sampleNames
    }

    // The interval stratifier needs only the presence of an overlapping feature.
    pub fn queryFeaturesIncludingOverlapping(&mut self, vc: Option<&VC>) -> HtsResult<bool> {
        match (vc, self.featureContext.as_mut()) {
            (Some(record), Some(source)) => source.overlaps(record),
            _ => Ok(false),
        }
    }
}
