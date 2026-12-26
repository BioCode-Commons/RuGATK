//! Native allele and site filter operations from AlleleFilterUtils.java.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native as annotations,
    failure::HtsResult,
    gatk_vcf_constants::{AS_FILTER_STATUS_KEY, SITE_LEVEL_FILTERS},
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantContext, VariantContextBuilder};
use rupicard_jdk::java::lang::j_str::JStr;

pub(crate) fn decodeASFilters(vc: &VariantContext) -> Vec<Vec<String>> {
    let Some(raw) = vc.getAttributeAsString(AS_FILTER_STATUS_KEY, None) else {
        return Vec::new();
    };
    annotations::decodeAnyASListWithRawDelim(&raw).into_iter().map(|values| {
        annotations::decodeAnyASList(&values).into_iter()
            .map(|s| JStr::from(s.as_str()).trim().to_string_lossy()).collect()
    }).collect()
}

pub(crate) fn encodeASFilters(filters: &[Vec<String>]) -> String {
    let entries = filters.iter().map(|v| annotations::encodeStringList(v)).collect::<Vec<_>>();
    annotations::encodeAnyASListWithRawDelim(&entries)
}

fn addAlleleFilters(current: Vec<String>, newFilters: &[String]) -> Vec<String> {
    if newFilters.is_empty() { return current; }
    if current.is_empty() || (current.len() == 1 && current[0] == SITE_LEVEL_FILTERS) {
        return newFilters.to_vec();
    }
    let mut merged = Vec::with_capacity(current.len() + newFilters.len());
    for name in current.into_iter().chain(newFilters.iter().cloned()) {
        if !merged.contains(&name) { merged.push(name); }
    }
    merged
}

pub(crate) fn addAlleleAndSiteFilters(
    vc: VariantContext,
    newAlleleFilters: &[Vec<String>],
    invalidatePreviousFilters: bool,
) -> HtsResult<VariantContext> {
    let Some(first) = newAlleleFilters.first() else { return Ok(vc) };
    let mut current = decodeASFilters(&vc);
    if !current.is_empty() && newAlleleFilters.len() != current.len() {
        return Ok(vc);
    }
    if current.is_empty() || invalidatePreviousFilters {
        current = vec![vec![SITE_LEVEL_FILTERS.to_owned()]; newAlleleFilters.len()];
    }
    let updated = current.into_iter().zip(newAlleleFilters)
        .map(|(previous, new)| addAlleleFilters(previous, new)).collect::<Vec<_>>();
    let mut builder = VariantContextBuilder::fromVariant(&vc);
    builder.attribute(AS_FILTER_STATUS_KEY, encodeASFilters(&updated));
    if invalidatePreviousFilters { builder.unfiltered(); }
    // Intersect only the newly generated allele sets. Previous site
    // filters stay in the builder unless explicitly invalidated.
    for name in first {
        if newAlleleFilters[1..].iter().all(|s| s.contains(name)) {
            builder.filter(name.as_str()).map_err(internal)?;
        }
    }
    if !invalidatePreviousFilters && builder.getFilters().is_none_or(<[_]>::is_empty) {
        builder.passFilters();
    }
    builder.makeOwned().map_err(internal)
}

pub(crate) fn getMergedASFilterString(
    vc: &VariantContext, isFiltered: &[bool], name: &str,
) -> HtsResult<String> {
    let filters = decodeASFilters(vc);
    if filters.len() != isFiltered.len() {
        return Err(crate::queryname_sam::exception("java.lang.IllegalArgumentException", "lists are not the same size"));
    }
    let mut updated = String::new();
    for (i, (current, &failed)) in filters.into_iter().zip(isFiltered).enumerate() {
        if i != 0 { updated.push('|'); }
        let names = if failed { addAlleleFilters(current, &[name.to_owned()]) } else { current };
        updated.push_str(&names.join(","));
    }
    Ok(updated)
}
