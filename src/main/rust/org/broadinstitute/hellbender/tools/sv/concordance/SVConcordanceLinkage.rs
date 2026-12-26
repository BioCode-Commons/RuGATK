#![allow(non_snake_case)]
use crate::{
    canonical_sv_linkage::{self, CanonicalLinkageResult},
    failure::HtsResult,
    gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    sv_call_record::ActiveCall as Call,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Args,
};
// Asymmetric rule. A simple deletion/duplication can match a truth CNV,
// while an eval CNV is only eligible for a match to a truth CNV.
pub(crate) fn areClusterable(
    a: &Call,
    b: &Call,
    args: &Args,
) -> HtsResult<Option<CanonicalLinkageResult>> {
    if (a.svType == Type::CNV || b.svType != Type::CNV) && a.svType != b.svType {
        return Ok(None);
    }
    canonical_sv_linkage::areClusterable(a, b, args)
}
