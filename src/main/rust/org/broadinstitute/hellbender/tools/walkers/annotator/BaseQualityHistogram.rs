//! VCF INFO header metadata only.

pub(crate) const NAME: &str = "BaseQualityHistogram";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::BASE_QUAL_HISTOGRAM_KEY]
}
