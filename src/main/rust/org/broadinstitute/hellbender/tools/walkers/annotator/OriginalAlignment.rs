//! VCF INFO header metadata only.

pub(crate) const NAME: &str = "OriginalAlignment";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::ORIGINAL_CONTIG_MISMATCH_KEY]
}
