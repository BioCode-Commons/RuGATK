//! Reference and feature lookups are relative to the padded span.
#![allow(non_snake_case)]
use crate::{
    assembly_region::AssemblyRegionWithReads, assembly_region_evaluator::FeatureContext,
    failure::HtsResult, reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
pub struct PaddedReferenceContext<'a> {
    pub interval: &'a SimpleInterval,
    pub reference: Option<&'a mut ReferenceContext>,
}
impl PaddedReferenceContext<'_> {
    pub fn getBases(&mut self) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        match self.reference.as_deref_mut() {
            None => Ok(std::borrow::Cow::Borrowed(&[])),
            Some(r) => r.getBases(
                self.interval.getContig(),
                self.interval.getStart(),
                self.interval.getEnd(),
            ),
        }
    }
}
pub struct AssemblyRegionWalkerContext<'a, 'r, F> {
    assemblyRegion: AssemblyRegionWithReads<'a>,
    referenceContext: Option<&'r mut ReferenceContext>,
    featureContext: Option<&'r mut F>,
}
impl<'a, 'r, F> AssemblyRegionWalkerContext<'a, 'r, F> {
    pub fn new(
        assemblyRegion: AssemblyRegionWithReads<'a>,
        referenceContext: Option<&'r mut ReferenceContext>,
        featureContext: Option<&'r mut F>,
    ) -> Self {
        Self {
            assemblyRegion,
            referenceContext,
            featureContext,
        }
    }
    pub fn getAssemblyRegion(&self) -> &AssemblyRegionWithReads<'a> {
        &self.assemblyRegion
    }
    pub fn getReferenceContext(&mut self) -> PaddedReferenceContext<'_> {
        PaddedReferenceContext {
            interval: self.assemblyRegion.getPaddedSpan(),
            reference: self.referenceContext.as_deref_mut(),
        }
    }
    pub fn getFeatureContext(&mut self) -> FeatureContext<'_, F> {
        FeatureContext {
            interval: self.assemblyRegion.getPaddedSpan(),
            features: self.featureContext.as_deref_mut(),
        }
    }
}
