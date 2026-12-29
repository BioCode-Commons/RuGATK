//! Header metadata for an existing VCF INFO field.
use crate::gatk_vcf_constants::AS_SB_TABLE_KEY;

pub(crate) const NAME: &str = "AS_StrandBiasMutectAnnotation";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[AS_SB_TABLE_KEY]
}
