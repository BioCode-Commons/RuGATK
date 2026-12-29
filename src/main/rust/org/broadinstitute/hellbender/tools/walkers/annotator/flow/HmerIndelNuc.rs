//! Header and INFO serialization for the nucleotide field from FlowAnnotatorBase.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute as Value;

pub const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::FLOW_HMER_INDEL_NUC]
}

/// Preserve an explicit missing value at each unresolved alternate. An
/// absent field is handled by the caller before constructing the list.
pub fn formatNucleotides(values: impl Iterator<Item = Option<char>>) -> Value {
    Value::List(values.map(|base| {
        base.map_or(Value::Null, |c| Value::String(c.to_string()))
    }).collect())
}
