#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, VariantAttribute as Value, VariantContext as VC,
};
pub(crate) struct SVAlleleCounter {
    pub(crate) counts: Value,
    pub(crate) frequencies: Value,
    pub(crate) number: Value,
}
impl SVAlleleCounter {
    pub(crate) fn new(alleles: &[Allele], v: &VC) -> HtsResult<Self> {
        let mut counts = vec![0i32; alleles.len()];
        let mut number = 0;
        for g in v.getGenotypes().iterator().map_err(internal)? {
            for a in g.getAlleles() {
                if a.isNoCall() {
                    continue;
                }
                number += 1;
                for (i, alt) in alleles.iter().enumerate() {
                    if a == alt {
                        counts[i] += 1
                    }
                }
            }
        }
        let frequencies = counts.iter().map(|&n| n as f64 / number as f64).collect();
        Ok(Self {
            counts: Value::Integers(counts),
            frequencies: Value::Doubles(frequencies),
            number: Value::Integer(number),
        })
    }
}
