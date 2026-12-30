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
        C::SYMB_ALT_STRING_DEL,
        C::SYMB_ALT_STRING_DUP,
        "DUP_INV",
        C::SYMB_ALT_STRING_INS,
        C::SYMB_ALT_STRING_INV,
        C::BREAKEND_STR,
        C::CPX_SV_SYB_ALT_ALLELE_STR,
    ]
    .into_iter()
    .collect()
}

pub struct SvType {
    pub(super) variantChromosome: String,
    pub(super) variantStart: i32,
    pub(super) variantStop: i32,
    pub(super) variantId: String,
    pub(super) refAllele: Allele,
    pub(super) altAllele: Allele,
    pub(super) svLen: i32,
    pub(super) typeSpecificAttributes: Vec<(String, VariantAttribute)>,
    pub(super) typeName: &'static str,
    pub(super) applicableEnd: bool,
    pub(super) applicableLength: bool,
}

impl SvType {
    pub fn getBasicInformation(&self) -> VariantContextBuilder {
        let mut builder = VariantContextBuilder::new();
        let stop = if self.hasApplicableEnd() {
            self.variantStop
        } else {
            self.variantStart
        };
        builder
            .chr(self.variantChromosome.as_str())
            .start(i64::from(self.variantStart))
            .stop(i64::from(stop))
            .id(self.variantId.as_str())
            .alleles(vec![self.refAllele.clone(), self.altAllele.clone()]);
        if self.hasApplicableEnd() {
            builder
                .attribute(VCFConstants::END_KEY, self.variantStop)
                .attribute(SVTYPE, self.typeName)
                .attribute(SVLEN, self.svLen);
        } else {
            builder.attribute(SVTYPE, self.typeName);
        }
        for (key, value) in &self.typeSpecificAttributes {
            builder.attribute(key.as_str(), value.clone());
        }
        builder
    }

    pub fn getVariantChromosome(&self) -> &str {
        &self.variantChromosome
    }
    pub fn getVariantStart(&self) -> i32 {
        self.variantStart
    }
    pub fn getVariantStop(&self) -> i32 {
        self.variantStop
    }
    pub fn getInternalVariantId(&self) -> &str {
        &self.variantId
    }
    pub fn getRefAllele(&self) -> &Allele {
        &self.refAllele
    }
    pub fn getAltAllele(&self) -> &Allele {
        &self.altAllele
    }
    pub fn getSVLength(&self) -> i32 {
        self.svLen
    }
    pub fn getTypeSpecificAttributes(&self) -> &[(String, VariantAttribute)] {
        &self.typeSpecificAttributes
    }
    pub fn hasApplicableEnd(&self) -> bool {
        self.applicableEnd
    }
    pub fn hasApplicableLength(&self) -> bool {
        self.applicableLength
    }
}
impl std::fmt::Display for SvType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.typeName)
    }
}

pub fn makeLocationString(chr1: &str, pos1: i32, chr2: &str, pos2: i32) -> String {
    if chr1 == chr2 {
        format!("{chr1}_{pos1}_{pos2}")
    } else {
        format!("{chr1}_{pos1}_{chr2}_{pos2}")
    }
}

// SvType's Java equality intentionally excludes coordinates and REF. Runtime
// class identity is checked by the concrete native wrappers before this helper.
impl SvType {
    pub(crate) fn equalsFields(&self, other: &Self) -> crate::failure::HtsResult<bool> {
        if self.svLen != other.svLen
            || self.variantId != other.variantId
            || !self.altAllele.equals(&other.altAllele)
            || self.typeSpecificAttributes.len() != other.typeSpecificAttributes.len()
        {
            return Ok(false);
        }
        for (key, value) in &self.typeSpecificAttributes {
            let Some((_, rhs)) = other.typeSpecificAttributes.iter().find(|(k, _)| k == key) else {
                return Ok(false);
            };
            if !attributeEquals(value, rhs)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub fn hashCode(&self) -> crate::failure::HtsResult<i32> {
        let mut map = 0i32;
        for (key, value) in &self.typeSpecificAttributes {
            map = map.wrapping_add(javaStringHash(key) ^ attributeHash(value)?);
        }
        Ok(javaStringHash(&self.variantId)
            .wrapping_mul(31)
            .wrapping_add(self.altAllele.hashCode())
            .wrapping_mul(31)
            .wrapping_add(self.svLen)
            .wrapping_mul(31)
            .wrapping_add(map))
    }
}
fn javaStringHash(s: &str) -> i32 {
    s.encode_utf16()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(i32::from(c)))
}
fn doubleBits(value: f64) -> u64 {
    if value.is_nan() {
        0x7ff8000000000000
    } else {
        value.to_bits()
    }
}
fn floatBits(value: f32) -> u32 {
    if value.is_nan() {
        0x7fc00000
    } else {
        value.to_bits()
    }
}
fn identityAttribute() -> crate::failure::Failure {
    crate::failure::Failure(
        69,
        "Java identity-valued SV attributes require an explicit identity-bearing representation"
            .into(),
    )
}
fn attributeEquals(a: &VariantAttribute, b: &VariantAttribute) -> crate::failure::HtsResult<bool> {
    use VariantAttribute::*;
    Ok(match (a, b) {
        (Null, _) => return Err(crate::failure::Failure(3, "java.lang.NullPointerException: Cannot invoke \"Object.equals(Object)\" because the return value of \"java.util.Map$Entry.getValue()\" is null".into())),
        (Missing, Missing) => true, (Missing, String(s)) | (String(s), Missing) => s == ".",
        (String(a), String(b)) => a == b, (Integer(a), Integer(b)) => a == b,
        (Long(a), Long(b)) => a == b, (Float(a), Float(b)) => floatBits(*a) == floatBits(*b),
        (Double(a), Double(b)) => doubleBits(*a) == doubleBits(*b), (Boolean(a), Boolean(b)) => a == b,
        (Character(a), Character(b)) => a == b, (Allele(a), Allele(b)) => a.equals(b),
        (List(a), List(b)) => {
            if a.len() != b.len() { false } else {
                let mut same = true;
                for (x,y) in a.iter().zip(b) {
                    if matches!(x, Null) { if !matches!(y, Null) {same=false;break;} }
                    else if !attributeEquals(x,y)? {same=false;break;}
                }
                same
            }
        },
        (Likelihoods(_)|Alleles(_)|Integers(_)|Doubles(_), _) => return Err(identityAttribute()),
        _ => false,
    })
}
fn attributeHash(value: &VariantAttribute) -> crate::failure::HtsResult<i32> {
    use VariantAttribute::*;
    Ok(match value {
        Null => 0,
        Missing => javaStringHash("."),
        String(s) => javaStringHash(s),
        Integer(v) => *v,
        Long(v) => (*v ^ (*v >> 32)) as i32,
        Float(v) => floatBits(*v) as i32,
        Double(v) => {
            let b = doubleBits(*v);
            (b ^ (b >> 32)) as i32
        }
        Boolean(v) => {
            if *v {
                1231
            } else {
                1237
            }
        }
        Character(v) => *v as i32,
        Allele(v) => v.hashCode(),
        List(values) => {
            let mut h = 1i32;
            for v in values {
                h = h.wrapping_mul(31).wrapping_add(attributeHash(v)?);
            }
            h
        }
        Likelihoods(_) | Alleles(_) | Integers(_) | Doubles(_) => return Err(identityAttribute()),
    })
}
