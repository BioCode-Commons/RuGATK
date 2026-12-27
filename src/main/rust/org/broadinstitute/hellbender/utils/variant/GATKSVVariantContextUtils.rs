//! Allele calls from sample and reference copy numbers.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;
pub(crate) fn getAlleleForCopyNumber(copy: i32, ploidy: i32, reference: &Allele) -> Allele {
    match copy.cmp(&ploidy) {
        std::cmp::Ordering::Greater => Allele::SV_SIMPLE_DUP,
        std::cmp::Ordering::Less => Allele::SV_SIMPLE_DEL,
        std::cmp::Ordering::Equal => reference.clone(),
    }
}
pub(crate) fn copies(n: i32, a: &Allele) -> HtsResult<Vec<Allele>> {
    let n = usize::try_from(n)
        .map_err(|_| exception("java.lang.IllegalArgumentException", format!("List length = {n}")))?;
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(internal)?;
    v.resize(n, a.clone());
    Ok(v)
}
pub(crate) fn makeGenotypeAllelesFromCopyNumber(
    copy: i32,
    ploidy: i32,
    reference: &Allele,
) -> HtsResult<Vec<Allele>> {
    let allele = getAlleleForCopyNumber(copy, ploidy, reference);
    if ploidy == 0 {
        return Ok(vec![Allele::NO_CALL]);
    }
    if ploidy == 1 {
        return Ok(vec![allele]);
    }
    if allele == Allele::SV_SIMPLE_DUP {
        return copies(ploidy, &Allele::NO_CALL);
    }
    if ploidy == 2 {
        return Ok(vec![
            if copy == 0 {
                allele.clone()
            } else {
                reference.clone()
            },
            allele,
        ]);
    }
    let mut alleles = copies(copy.max(0), reference)?;
    alleles.extend(copies(ploidy.wrapping_sub(copy), &Allele::SV_SIMPLE_DEL)?);
    Ok(alleles)
}
