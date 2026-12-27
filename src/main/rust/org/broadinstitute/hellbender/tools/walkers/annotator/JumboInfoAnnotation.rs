//! Jumbo INFO annotations registered in the 4.7.0.0 descriptor. The joint
//! tools request descriptions without the likelihoods needed for annotate().
#[derive(Clone, Copy)]
pub(crate) enum JumboInfoAnnotation {
    AssemblyComplexity,
    HaplotypeFilteringAnnotation,
}

impl super::Annotation for JumboInfoAnnotation {
    const NAME: &'static str = stringify!(JumboInfoAnnotation);
}

#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
impl crate::variant_annotator::VariantAnnotation for JumboInfoAnnotation {
    fn annotationType(&self) -> ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType {
        ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType::INFO
    }

    fn getKeyNames(&self) -> &'static [&'static str] {
        use crate::gatk_vcf_constants::*;
        match self {
            Self::AssemblyComplexity => &[HAPLOTYPE_EQUIVALENCE_COUNTS_KEY,
                HAPLOTYPE_COMPLEXITY_KEY, HAPLOTYPE_DOMINANCE_KEY],
            Self::HaplotypeFilteringAnnotation => &[HAPLOTYPES_BEFORE_FILTERING_KEY,
                HAPLOTYPES_FILTERED_KEY],
        }
    }
}
