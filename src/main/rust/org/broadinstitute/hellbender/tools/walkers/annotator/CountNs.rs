//! VCF INFO header metadata only.

pub(crate) const NAME: &str = "CountNs";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::N_COUNT_KEY]
}
