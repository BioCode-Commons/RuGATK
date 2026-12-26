//! Per-allele observations when the filtering engine is null.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantContext};

pub(crate) fn getDataByAllele<T>(
    vc: &VariantContext,
    getData: impl Fn(&Genotype) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<Vec<T>>> {
    combineDataByAllele(vc, vc.getAlleles().len(), getData)
}

pub(crate) fn getAltDataByAllele<T>(
    vc: &VariantContext,
    getData: impl Fn(&Genotype) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<Vec<T>>> {
    combineDataByAllele(vc, vc.getAlternateAlleles().len(), getData)
}

fn combineDataByAllele<T>(
    vc: &VariantContext,
    count: usize,
    getData: impl Fn(&Genotype) -> HtsResult<Option<Vec<T>>>,
) -> HtsResult<Vec<Vec<T>>> {
    // VariantContext rejects duplicate alleles, so insertion order in
    // Java's LinkedHashMap is precisely the input allele order.
    let mut groups = (0..count).map(|_| Vec::new()).collect::<Vec<_>>();
    for g in vc.getGenotypes().iterator().map_err(internal)? {
        if let Some(values) = getData(g)? {
            for (group, value) in groups.iter_mut().zip(values) {
                group.push(value);
            }
        }
    }
    Ok(groups)
}
