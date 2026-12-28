//! Basic VCF fields shared by GATK structural-variant types.
#![allow(non_snake_case)]
use crate::gatksv_vcf_constants::{SVLEN, SVTYPE};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, VariantAttribute, VariantContextBuilder},
    vcf::VCFConstants,
};

pub fn getKnownTypes() -> std::collections::BTreeSet<&'static str> {
    use crate::gatksv_vcf_constants as C;
    // SimpleSVType.SupportedType uses DUP_INV as its name and DUP:INV as ALT.
    [
        C::SYMB_ALT_STRING_DEL, C::SYMB_ALT_STRING_DUP, "DUP_INV",
        C::SYMB_ALT_STRING_INS, C::SYMB_ALT_STRING_INV,
        C::BREAKEND_STR, C::CPX_SV_SYB_ALT_ALLELE_STR,
    ].into_iter().collect()
}

pub struct SvType {
    pub(super) variantChromosome: String,
    pub(super) variantStart: i32,
    pub(super) variantStop: i32,
    pub(super) variantId: String,
    pub(super) refAllele: Allele,
    pub(super) altAllele: Allele,
    pub(super) svLen: i32,
    pub(super) typeSpecificAttributes: Vec<(&'static str, VariantAttribute)>,
    pub(super) typeName: &'static str,
    pub(super) applicableEnd: bool,
    pub(super) applicableLength: bool,
}

impl SvType {
    pub const NO_APPLICABLE_END: i32 = -1;
    pub const NO_APPLICABLE_LEN: i32 = -1;

    pub fn makeLocationString(chr1: &str, pos1: i32, chr2: &str, pos2: i32) -> String {
        let sep = crate::gatksv_vcf_constants::INTERVAL_VARIANT_ID_FIELD_SEPARATOR;
        if chr1 == chr2 {
            format!("{chr1}{sep}{pos1}{sep}{pos2}")
        } else {
            format!("{chr1}{sep}{pos1}{sep}{chr2}{sep}{pos2}")
        }
    }

    pub fn getBasicInformation(&self) -> VariantContextBuilder {
        let mut builder = VariantContextBuilder::new();
        let stop = if self.hasApplicableEnd() { self.variantStop } else { self.variantStart };
        builder.chr(self.variantChromosome.as_str())
            .start(i64::from(self.variantStart))
            .stop(i64::from(stop))
            .id(self.variantId.as_str())
            .alleles(vec![self.refAllele.clone(), self.altAllele.clone()]);
        if self.hasApplicableEnd() {
            builder.attribute(VCFConstants::END_KEY, self.variantStop)
                .attribute(SVTYPE, self.typeName)
                .attribute(SVLEN, self.svLen);
        } else {
            builder.attribute(SVTYPE, self.typeName);
        }
        for (key, value) in &self.typeSpecificAttributes {
            builder.attribute(*key, value.clone());
        }
        builder
    }

    pub fn getVariantChromosome(&self) -> &str { &self.variantChromosome }
    pub fn getVariantStart(&self) -> i32 { self.variantStart }
    pub fn getVariantStop(&self) -> i32 { self.variantStop }
    pub fn getInternalVariantId(&self) -> &str { &self.variantId }
    pub fn getRefAllele(&self) -> &Allele { &self.refAllele }
    pub fn getAltAllele(&self) -> &Allele { &self.altAllele }
    pub fn getSVLength(&self) -> i32 { self.svLen }
    pub fn getTypeSpecificAttributes(&self) -> &[(&'static str, VariantAttribute)] {
        &self.typeSpecificAttributes
    }
    pub fn hasApplicableEnd(&self) -> bool { self.applicableEnd }
    pub fn hasApplicableLength(&self) -> bool { self.applicableLength }
}
impl std::fmt::Display for SvType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.typeName)
    }
}
