//! Final-pass annotation, site/allele decisions, and statistics accumulation.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native as annotations,
    error_probabilities::{self, ErrorProbabilities},
    failure::HtsResult,
    filtering_output_stats_native::FilteringOutputStats,
    gatk_vcf_constants as keys,
    mutect2_filtering_engine_native::{EPSILON, MIN_REPORTABLE_ERROR_PROBABILITY},
    queryname_sam::exception,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantContext, VariantContextBuilder};
use rupicard_jdk::java::lang::math::{max_f64, min_f64};

fn putSiteFilter(filters: &mut Vec<(String, f64)>, name: &str, probability: f64) {
    // LinkedHashMap replaces the value without moving an existing key.
    if let Some((_, value)) = filters.iter_mut().find(|(key, _)| key == name) {
        *value = probability;
    } else {
        filters.push((name.to_owned(), probability));
    }
}

fn getDistinctFiltersForAllele(filters: Vec<String>) -> Vec<String> {
    let mut distinct = Vec::new();
    for name in filters {
        if !distinct.contains(&name) {
            distinct.push(name);
        }
    }
    if distinct.len() > 1 {
        distinct.retain(|name| name != keys::SITE_LEVEL_FILTERS);
    }
    if distinct.is_empty() {
        distinct.push(keys::SITE_LEVEL_FILTERS.to_owned());
    }
    distinct
}

/// Apply the original final-pass decisions to evaluated filter probabilities.
/// The caller supplies the same filter collection used by the statistics
/// accumulator. Learning, threshold estimation and traversal remain separate.
pub fn applyFiltersAndAccumulateOutputStats(
    vc: &VariantContext,
    errors: &ErrorProbabilities<'_>,
    statistics: &mut FilteringOutputStats<'_>,
    threshold: f64,
) -> HtsResult<VariantContext> {
    let mut builder = VariantContextBuilder::fromVariant(vc);
    // Match filters(new HashSet<>()) rather than the immutable empty set
    // installed by passFilters(): the final decision can add site filters.
    builder.filters(std::iter::empty::<&str>());
    statistics.recordCall(errors, threshold - EPSILON)?;
    let errorThreshold = min_f64(1.0 - EPSILON, max_f64(EPSILON, threshold));
    let alleleStatusByFilter = errors
        .getProbabilitiesForAlleleFilters()
        .filter(|(_, values)| !values.is_empty())
        .map(|(filter, values)| {
            values
                .iter()
                .map(|&p| {
                    if p > errorThreshold {
                        filter.filterName()
                    } else {
                        keys::SITE_LEVEL_FILTERS
                    }
                    .to_owned()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let distinctFiltersByAllele = error_probabilities::transpose(alleleStatusByFilter.clone())?
        .into_iter()
        .map(getDistinctFiltersForAllele)
        .collect::<Vec<_>>();
    let merged = distinctFiltersByAllele
        .iter()
        .map(|values| annotations::encodeStringList(values))
        .collect::<Vec<_>>();
    let mut iter = merged.into_iter();
    let mut ordered = Vec::new();
    for allele in vc.getAlternateAlleles() {
        ordered.push(if allele.isSymbolic() {
            keys::SITE_LEVEL_FILTERS.to_owned()
        } else {
            iter.next().ok_or_else(|| {
                exception("java.util.NoSuchElementException", "")
            })?
        });
    }
    builder.attribute(
        keys::AS_FILTER_STATUS_KEY,
        annotations::encodeAnyASListWithRawDelim(&ordered),
    );

    let mut siteFiltersWithErrorProb = Vec::new();
    for row in &alleleStatusByFilter {
        if let Some(first) = row.first() {
            if first != keys::SITE_LEVEL_FILTERS && row.iter().all(|value| value == first) {
                putSiteFilter(&mut siteFiltersWithErrorProb, first, 1.0);
            }
        }
    }
    for (filter, probability) in errors.getProbabilitiesForVariantFilters() {
        if let Some(annotation) = filter.phredScaledPosteriorAnnotationName() {
            if filter.requiredInfoAnnotations().iter().all(|key| vc.hasAttribute(key)) {
                builder.attribute(annotation, i32::from(crate::quality_utils::errorProbToQual(probability)?));
            }
        }
        if probability > errorThreshold {
            putSiteFilter(&mut siteFiltersWithErrorProb, filter.filterName(), probability);
        }
    }

    if siteFiltersWithErrorProb.is_empty()
        && !distinctFiltersByAllele.iter().all(Vec::is_empty)
    {
        // Preserve the original utility call even though its input already
        // excludes symbolic alleles: it removes positions by the original ALT
        // indices, which is observable for an early symbolic ALT.
        let alts = vc.getAlternateAlleles();
        let anyPassing = distinctFiltersByAllele.iter().enumerate()
            .filter(|(i, _)| !alts.get(*i).is_some_and(|allele| allele.isSymbolic()))
            .any(|(_, filters)| filters.iter().any(|name| name == keys::SITE_LEVEL_FILTERS));
        if !anyPassing {
            putSiteFilter(&mut siteFiltersWithErrorProb, keys::FAIL, 1.0);
        }
    }
    let maxErrorProb = siteFiltersWithErrorProb.iter().map(|(_, p)| *p)
        .reduce(max_f64).unwrap_or(1.0);
    let reportThreshold = min_f64(maxErrorProb, MIN_REPORTABLE_ERROR_PROBABILITY);
    for (name, probability) in siteFiltersWithErrorProb {
        if probability >= reportThreshold {
            builder.filter(name.as_str()).map_err(internal)?;
        }
    }
    builder.makeOwned().map_err(internal)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{mutect2_filter::Mutect2Filter, mutect_error_type::ErrorType};
    use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

    struct FailingAllele;
    impl Mutect2Filter for FailingAllele {
        fn isVariantFilter(&self) -> bool { false }
        fn errorType(&self) -> ErrorType { ErrorType::ARTIFACT }
        fn filterName(&self) -> &'static str { "new_filter" }
        fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> { None }
        fn requiredInfoAnnotations(&self) -> &'static [&'static str] { &[] }
        fn errorProbabilities(&self, _: &VariantContext) -> HtsResult<Vec<f64>> { Ok(vec![0.75]) }
    }

    #[test]
    fn final_filter_replaces_each_input_filter_state() {
        let filters: Vec<Box<dyn Mutect2Filter>> = vec![Box::new(FailingAllele)];
        for state in ["unfiltered", "pass", "filtered"] {
            let mut input = VariantContextBuilder::withLocation(
                "fixture", "chrSynthetic", 1, 1,
                vec![Allele::create("A", true).unwrap(), Allele::create("C", false).unwrap()],
            );
            match state {
                "filtered" => { input.filters(["old_filter"]); }
                "pass" => { input.passFilters(); }
                _ => { input.unfiltered(); }
            }
            let vc = input.makeOwned().unwrap();
            let errors = ErrorProbabilities::new(&filters, &vc).unwrap();
            let mut stats = FilteringOutputStats::new(&filters);
            let output = applyFiltersAndAccumulateOutputStats(&vc, &errors, &mut stats, 0.5).unwrap();
            assert_eq!(output.filtersInIterationOrder(), &["new_filter"], "{state}");
        }
    }
}
