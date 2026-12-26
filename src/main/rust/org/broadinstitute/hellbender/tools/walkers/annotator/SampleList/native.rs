//! INFO Samples in HTSJDK sample-name order.
use super::{
    info_field_annotation::{Fields, InfoFieldAnnotation},
    variant_annotation::VariantAnnotation,
    internal, HtsResult, ReferenceContext, VC,
};
use crate::gatk_vcf_constants::SAMPLE_LIST_KEY;

pub(super) struct SampleList;

impl VariantAnnotation for SampleList {
    fn getKeyNames(&self) -> &'static [&'static str] { &[SAMPLE_LIST_KEY] }
}

impl InfoFieldAnnotation for SampleList {
    fn annotate(&mut self, _: Option<&mut ReferenceContext>, vc: &VC, info: &mut Fields) -> HtsResult<()> {
        if vc.isMonomorphicInSamples().map_err(internal)? || !vc.hasGenotypes() {
            return Ok(());
        }
        let mut samples = String::new();
        for genotype in vc.getGenotypesOrderedByName().map_err(internal)? {
            if genotype.isCalled() && !genotype.isHomRef() {
                if !samples.is_empty() { samples.push(','); }
                samples.push_str(genotype.getSampleName().unwrap_or("null"));
            }
        }
        if !samples.is_empty() {
            info.push((SAMPLE_LIST_KEY, samples.into()));
        }
        Ok(())
    }
}
