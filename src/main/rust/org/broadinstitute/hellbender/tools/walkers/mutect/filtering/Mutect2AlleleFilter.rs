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

/// A missing INFO prerequisite returns an empty list (in contrast to a
/// site filter's all-zero vector), so callers can distinguish "not evaluated".
pub trait Mutect2AlleleFilter: crate::mutect2_filter::Mutect2Filter {
    fn calculateErrorProbabilityForAlleles(&self, vc: &VariantContext) -> HtsResult<Vec<f64>>;
}
pub fn errorProbabilities(
    filter: &impl Mutect2AlleleFilter,
    vc: &VariantContext,
) -> HtsResult<Vec<f64>> {
    if !filter
        .requiredInfoAnnotations()
        .iter()
        .all(|key| vc.hasAttribute(key))
    {
        return Ok(Vec::new());
    }
    let mut probabilities = filter.calculateErrorProbabilityForAlleles(vc)?;
    for value in &mut probabilities {
        *value = crate::mutect2_filtering_engine_native::roundFinitePrecisionErrors(*value)
    }
    Ok(probabilities)
}
