//! Jumbo FORMAT annotations. The engine only invokes annotate() when both
//! fragment and haplotype likelihoods are present. Neither joint tool has them.
#[cfg(feature = "gkl-bgzf")]
use super::{fragment_depth_per_allele_by_sample, orientation_bias_read_counts};

#[derive(Clone, Copy)]
pub(crate) enum JumboGenotypeAnnotation {
    FragmentDepthPerAlleleBySample,
    OrientationBiasReadCounts,
}

impl super::Annotation for JumboGenotypeAnnotation {
    const NAME: &'static str = stringify!(JumboGenotypeAnnotation);
}

#[cfg(feature = "gkl-bgzf")]
impl crate::variant_annotator::VariantAnnotation for JumboGenotypeAnnotation {
    fn annotationType(&self) -> ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType {
        ruhtsjdk::htsjdk::variant::vcf::SupportedHeaderLineType::FORMAT
    }

    fn getKeyNames(&self) -> &'static [&'static str] {
        match self {
            Self::FragmentDepthPerAlleleBySample => {
                fragment_depth_per_allele_by_sample::getKeyNames()
            }
            Self::OrientationBiasReadCounts => orientation_bias_read_counts::getKeyNames(),
        }
    }
}
