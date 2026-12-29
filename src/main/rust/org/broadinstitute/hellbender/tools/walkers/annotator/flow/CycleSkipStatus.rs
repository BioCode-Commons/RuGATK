//! CycleSkipStatus operations on the shared annotation window.
use super::HtsResult;
use crate::flow_based_key_codec::baseArrayToKey;
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub(super) const fn getKeyNames() -> &'static [&'static str] {
    &[crate::gatk_vcf_constants::FLOW_CYCLESKIP_STATUS]
}

pub(super) fn cycleSkip(reference: &Allele, alt: &Allele, left: &str, right: &str, order: &str) -> HtsResult<&'static str> {
    let key = |a: &Allele| baseArrayToKey(&[left.as_bytes(), a.getBases(), right.as_bytes()].concat(), order);
    let r = key(reference)?;
    let t = key(alt)?;
    Ok(if r.len() != t.len() {
        "cycle-skip"
    } else if r.iter().zip(&t).any(|(&x, &y)| (x == 0) ^ (y == 0)) {
        "possible-cycle-skip"
    } else {
        "non-skip"
    })
}
