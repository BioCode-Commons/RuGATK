//! Jumbo FORMAT annotations. The engine only invokes annotate() when both
//! fragment and haplotype likelihoods are present. Neither joint tool has them.
#[derive(Clone, Copy)]
pub(crate) enum JumboGenotypeAnnotation {
    FragmentDepthPerAlleleBySample,
    OrientationBiasReadCounts,
}

impl super::Annotation for JumboGenotypeAnnotation {
    const NAME: &'static str = stringify!(JumboGenotypeAnnotation);
}

#[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
impl crate::variant_annotator::VariantAnnotation for JumboGenotypeAnnotation {
    fn annotationType(&self) -> ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType {
        ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType::FORMAT
    }

    fn getKeyNames(&self) -> &'static [&'static str] {
        use crate::gatk_vcf_constants::{F1R2_KEY, F2R1_KEY, FRAGMENT_ALLELE_DEPTHS};
        match self {
            Self::FragmentDepthPerAlleleBySample => &[FRAGMENT_ALLELE_DEPTHS],
            Self::OrientationBiasReadCounts => &[F1R2_KEY, F2R1_KEY],
        }
    }
}
