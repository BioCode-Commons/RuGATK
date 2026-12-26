//! Variant classes used by both annotation extraction and scoring.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantContext};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum VariantType {
    SNP,
    INDEL,
}
impl VariantType {
    pub(crate) fn getVariantType(vc: &VariantContext) -> HtsResult<Self> {
        if vc.isSNP() || vc.isMNP() {
            Ok(Self::SNP)
        } else if vc.isStructuralIndel() || vc.isIndel() || vc.isMixed() || vc.isSymbolic() {
            Ok(Self::INDEL)
        } else {
            Err(exception(
                "java.lang.IllegalStateException",
                format!("Encountered unknown variant type: {:?}", vc.getType()),
            ))
        }
    }
    pub(crate) fn checkVariantType(
        vc: &VariantContext,
        resource: &VariantContext,
    ) -> HtsResult<bool> {
        if resource.isSNP() || resource.isMNP() {
            Ok(Self::getVariantType(vc)? == Self::SNP)
        } else if resource.isIndel() || resource.isMixed() || resource.isSymbolic() {
            Ok(Self::getVariantType(vc)? == Self::INDEL)
        } else {
            Ok(false)
        }
    }
    pub(crate) fn getAlleleSpecificVariantType(vc: &VariantContext, alt: &Allele) -> Self {
        if vc.getReference().length() == alt.length() {
            Self::SNP
        } else {
            Self::INDEL
        }
    }
}
