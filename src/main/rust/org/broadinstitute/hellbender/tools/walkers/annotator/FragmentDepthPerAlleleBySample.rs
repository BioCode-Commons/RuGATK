//! VCF FORMAT header key for FragmentDepthPerAlleleBySample.
use crate::gatk_vcf_constants::FRAGMENT_ALLELE_DEPTHS;

pub(crate) const NAME: &str = "FragmentDepthPerAlleleBySample";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[FRAGMENT_ALLELE_DEPTHS]
}
