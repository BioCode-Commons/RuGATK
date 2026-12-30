//! Complex structural-variant coordinates, alleles, length, and typed attributes.
//! Corresponds to GATK 4.7.0.0 CpxVariantType; variant inference is a separate layer.
#![allow(non_snake_case)]

use crate::{
    gatksv_vcf_constants::{CPX_SV_SYB_ALT_ALLELE_STR, INTERVAL_VARIANT_ID_FIELD_SEPARATOR},
    simple_interval::SimpleInterval,
    sv_type::SvType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, AlleleError, VariantAttribute};
use std::collections::BTreeMap;

pub struct CpxVariantType(SvType);

impl CpxVariantType {
    pub fn new(
        affectedRefRegion: &SimpleInterval,
        refBases: &[u8],
        altHaplotypeSequenceLength: i32,
        typeSpecificExtraAttributes: BTreeMap<String, VariantAttribute>,
    ) -> Result<Self, AlleleError> {
        let reference = Allele::create(refBases, true)?;
        let alternate = Allele::createAlternate(format!("<{CPX_SV_SYB_ALT_ALLELE_STR}>"))?;
        Ok(Self(SvType {
            variantChromosome: affectedRefRegion.getContig().to_owned(),
            variantStart: affectedRefRegion.getStart(),
            variantStop: affectedRefRegion.getEnd(),
            variantId: Self::getIDString(affectedRefRegion),
            refAllele: reference,
            altAllele: alternate,
            // Java int subtraction wraps, including negative caller-supplied lengths.
            svLen: altHaplotypeSequenceLength.wrapping_sub(affectedRefRegion.size()),
            typeSpecificAttributes: typeSpecificExtraAttributes.into_iter().collect(),
            typeName: CPX_SV_SYB_ALT_ALLELE_STR,
            applicableEnd: true,
            applicableLength: true,
        }))
    }

    pub fn toString(&self) -> &'static str {
        CPX_SV_SYB_ALT_ALLELE_STR
    }

    pub fn hasApplicableEnd(&self) -> bool {
        true
    }

    pub fn hasApplicableLength(&self) -> bool {
        true
    }

    fn getIDString(affectedRefRegion: &SimpleInterval) -> String {
        format!(
            "{CPX_SV_SYB_ALT_ALLELE_STR}{INTERVAL_VARIANT_ID_FIELD_SEPARATOR}{}",
            affectedRefRegion.toString()
        )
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
        f.write_str(self.toString())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complex_variant_preserves_region_reference_and_symbolic_allele() {
        let interval = SimpleInterval::new(Some("chrUn_17"), 101, 200).unwrap();
        let variant = CpxVariantType::new(&interval, b"acg", 117, BTreeMap::new()).unwrap();
        assert_eq!(variant.getVariantChromosome(), "chrUn_17");
        assert_eq!(variant.getVariantStart(), 101);
        assert_eq!(variant.getVariantStop(), 200);
        assert_eq!(variant.getInternalVariantId(), "CPX_chrUn_17:101-200");
        assert_eq!(variant.getSVLength(), 17);
        assert_eq!(variant.getRefAllele().getDisplayString(), "ACG");
        assert!(variant.getRefAllele().isReference());
        assert_eq!(variant.getAltAllele().getDisplayString(), "<CPX>");
        assert!(variant.getAltAllele().isSymbolic());
        assert!(variant.hasApplicableEnd() && variant.hasApplicableLength());
        assert_eq!(variant.toString(), "CPX");
        let builder = variant.getBasicInformation();
        assert_eq!(builder.getContig(), Some("chrUn_17"));
        assert_eq!(builder.getStart(), 101);
        assert_eq!(builder.getStop(), 200);
        assert_eq!(builder.getID(), Some("CPX_chrUn_17:101-200"));
        let attributes = builder.getAttributes().unwrap();
        assert_eq!(attributes.get("END"), Some(&VariantAttribute::Integer(200)));
        assert_eq!(attributes.get("SVLEN"), Some(&VariantAttribute::Integer(17)));
        assert_eq!(attributes.get("SVTYPE"), Some(&VariantAttribute::from("CPX")));
    }

    #[test]
    fn owned_extra_keys_keep_typed_values_and_override_basic_attributes() {
        let interval = SimpleInterval::new(Some("chr1"), 1, 8).unwrap();
        let mut attributes = BTreeMap::new();
        attributes.insert(format!("runtime_{}", 7), VariantAttribute::Long(9_000_000_001));
        attributes.insert("CPX_FLAGS".into(), VariantAttribute::Boolean(false));
        attributes.insert("CPX_LIST".into(), VariantAttribute::List(vec![1.into(), "segment".into()]));
        attributes.insert("CPX_NULL".into(), VariantAttribute::Null);
        attributes.insert("CPX_MISSING".into(), VariantAttribute::Missing);
        attributes.insert("CPX_DOUBLE".into(), VariantAttribute::Double(-0.5));
        attributes.insert("END".into(), VariantAttribute::Integer(37));
        attributes.insert("SVTYPE".into(), VariantAttribute::from("custom"));
        attributes.insert("SVLEN".into(), VariantAttribute::Integer(-91));
        let variant = CpxVariantType::new(&interval, b"N", 9, attributes.clone()).unwrap();
        assert_eq!(variant.getSVLength(), 1);
        assert_eq!(variant.getVariantStop(), 8);
        assert_eq!(variant.toString(), "CPX");
        let held = variant.getTypeSpecificAttributes().iter().cloned().collect::<BTreeMap<_, _>>();
        assert_eq!(held, attributes);
        let builder = variant.getBasicInformation();
        assert_eq!(builder.getStop(), 8);
        for (key, value) in &attributes {
            assert_eq!(builder.getAttributes().unwrap().get(key), Some(value));
        }
    }

    #[test]
    fn length_arithmetic_uses_java_int_wrapping() {
        let interval = SimpleInterval::new(Some("chr1"), 2, 3).unwrap();
        let variant = CpxVariantType::new(&interval, b"A", i32::MIN, BTreeMap::new()).unwrap();
        assert_eq!(variant.getSVLength(), i32::MAX - 1);
        let zero = CpxVariantType::new(&interval, b"A", 2, BTreeMap::new()).unwrap();
        assert_eq!(zero.getSVLength(), 0);
    }
}
