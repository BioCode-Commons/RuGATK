//! Symbolic CPX allele and basic fields for one interpreted assembly.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatksv_vcf_constants::{CPX_SV_SYB_ALT_ALLELE_STR, INTERVAL_VARIANT_ID_FIELD_SEPARATOR},
    simple_interval::SimpleInterval,
    simple_sv_type::createBracketedSymbAlleleString,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantAttribute};

pub struct CpxVariantType(SvType);

impl CpxVariantType {
    pub fn new(
        affectedRefRegion: &SimpleInterval,
        refBases: &[u8],
        altHaplotypeSequenceLength: i32,
        typeSpecificExtraAttributes: Vec<(&'static str, VariantAttribute)>,
    ) -> HtsResult<Self> {
        let reference = Allele::create(refBases, true).map_err(|e| Failure(3, e.to_string()))?;
        let alternate =
            Allele::createAlternate(createBracketedSymbAlleleString(CPX_SV_SYB_ALT_ALLELE_STR))
                .map_err(|e| Failure(3, e.to_string()))?;
        Ok(Self(SvType {
            variantChromosome: affectedRefRegion.getContig().to_owned(),
            variantStart: affectedRefRegion.getStart(),
            variantStop: affectedRefRegion.getEnd(),
            variantId: Self::getIDString(affectedRefRegion),
            refAllele: reference,
            altAllele: alternate,
            svLen: altHaplotypeSequenceLength.wrapping_sub(affectedRefRegion.size()),
            typeSpecificAttributes: typeSpecificExtraAttributes,
            typeName: CPX_SV_SYB_ALT_ALLELE_STR,
            applicableEnd: true,
            applicableLength: true,
        }))
    }
    fn getIDString(region: &SimpleInterval) -> String {
        format!("{CPX_SV_SYB_ALT_ALLELE_STR}{INTERVAL_VARIANT_ID_FIELD_SEPARATOR}{region}")
    }
}
impl std::ops::Deref for CpxVariantType {
    type Target = SvType;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl std::fmt::Display for CpxVariantType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(CPX_SV_SYB_ALT_ALLELE_STR)
    }
}
