//! One callback per locus, including loci without read support. The evaluator
//! selects the probability model; these adapters supply its inputs in order.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state::ActivityProfileState, failure::HtsResult,
    locus_walker_context::PileupElement as Row, reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
pub struct PileupElement<'a>(pub(crate) &'a Row);
impl PileupElement<'_> {
    pub fn getBase(&self) -> u8 {
        self.0.base
    }
    pub fn getQual(&self) -> u8 {
        self.0.quality
    }
    pub fn getOffset(&self) -> i32 {
        self.0.offset
    }
    pub fn isDeletion(&self) -> bool {
        self.0.deletion
    }
    pub fn getMappingQual(&self) -> u8 {
        self.0.mappingQuality
    }
    pub fn sampleIndex(&self) -> usize {
        self.0.sample
    }
    pub fn isReverseStrand(&self) -> bool {
        self.0.reverse
    }
}
pub struct AlignmentContext<'a> {
    pub interval: &'a SimpleInterval,
    pub(crate) elements: &'a [Row],
}
impl AlignmentContext<'_> {
    pub fn getBasePileup(&self) -> impl ExactSizeIterator<Item = PileupElement<'_>> {
        self.elements.iter().map(PileupElement)
    }
}
pub struct FeatureContext<'a, F> {
    pub interval: &'a SimpleInterval,
    pub features: Option<&'a mut F>,
}
/// Like the Java @FunctionalInterface, this does not provide a scoring model.
/// Access to the reference uses the interval supplied with the pileup.
pub trait AssemblyRegionEvaluator<F = ()> {
    fn isActive(
        &mut self,
        locusPileup: AlignmentContext<'_>,
        referenceContext: Option<&mut ReferenceContext>,
        featureContext: FeatureContext<'_, F>,
    ) -> HtsResult<ActivityProfileState>;
}

impl<E: AssemblyRegionEvaluator<F> + ?Sized, F> AssemblyRegionEvaluator<F> for &mut E {
    fn isActive(
        &mut self,
        locusPileup: AlignmentContext<'_>,
        referenceContext: Option<&mut ReferenceContext>,
        featureContext: FeatureContext<'_, F>,
    ) -> HtsResult<ActivityProfileState> {
        (**self).isActive(locusPileup, referenceContext, featureContext)
    }
}
