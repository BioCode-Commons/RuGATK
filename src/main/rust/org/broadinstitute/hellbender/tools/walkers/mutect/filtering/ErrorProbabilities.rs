//! Per-record aggregation of evaluated Mutect2 filters.
//! Keep the insertion order of the LinkedHashMap separate from error categories.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::roundFinitePrecisionErrors, mutect_error_type::ErrorType,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

type Filter<'a> = &'a (dyn Mutect2Filter + 'a);
type Row<'a> = (Filter<'a>, Vec<f64>);
pub struct ErrorProbabilities<'a> {
    pub(crate) filters: &'a [Box<dyn Mutect2Filter + 'a>],
    pub(crate) filterIndices: Vec<usize>,
    alleleProbabilitiesByFilter: Vec<Row<'a>>,
    probabilitiesByTypeAndAllele: Vec<(ErrorType, Vec<f64>)>,
    combinedErrorProbabilitiesByAllele: Vec<f64>,
}

fn dimensionError() -> crate::failure::Failure {
    exception(
        "java.lang.IllegalArgumentException",
        "lists are not the same size",
    )
}

impl<'a> ErrorProbabilities<'a> {
    /// Each owned filter corresponds to a distinct key in the original map,
    /// even when two filter instances have the same name.
    pub fn new(filters: &'a [Box<dyn Mutect2Filter + 'a>], vc: &VariantContext) -> HtsResult<Self> {
        let mut rows = Vec::with_capacity(filters.len());
        let alts = vc.getAlternateAlleles();
        let mut filterIndices = Vec::with_capacity(filters.len());
        for (slot, filter) in filters.iter().enumerate() {
            let mut v = filter.errorProbabilities(vc)?;
            // Empty lists are dropped before removing symbolic alleles. A
            // previously evaluated row may therefore have length zero below.
            if v.is_empty() {
                continue;
            }
            let mut index = 0;
            v.retain(|_| {
                let keep = !alts.get(index).is_some_and(|a| a.isSymbolic());
                index += 1;
                keep
            });
            filterIndices.push(slot);
            rows.push((filter.as_ref(), v));
        }
        // Reduce one column at a time, without materializing the transpose.
        // All filters are evaluated before checking the column lengths.
        let mut groups: Vec<(ErrorType, Vec<f64>)> = Vec::new();
        for (filter, row) in &rows {
            let key = filter.errorType();
            if let Some((_, maxima)) = groups.iter_mut().find(|(k, _)| *k == key) {
                if maxima.len() != row.len() {
                    return Err(dimensionError());
                }
                for (a, &b) in maxima.iter_mut().zip(row) {
                    // Java Double.compare: NaN exceeds all numbers, +0 > -0.
                    if !a.is_nan() && (b.is_nan() || b.total_cmp(a).is_gt()) {
                        *a = b
                    }
                }
            } else {
                groups.push((key, row.clone()));
            }
        }
        let width = groups.first().map_or(0, |(_, v)| v.len());
        if groups.iter().any(|(_, v)| v.len() != width) {
            return Err(dimensionError());
        }
        let mut combined = vec![1.; width];
        // Preserve deterministic first-filter category order. The original
        // reduces a JVM enum-key HashMap whose iteration order can vary with
        // runtime initialization. Three learned non-binary categories can
        // therefore differ in the final bits; this known parity gap is tracked
        // separately and must not be hidden with rounding or input-specific order.
        for (_, values) in &groups {
            for (total, p) in combined.iter_mut().zip(values) {
                *total *= 1. - p;
            }
        }
        for x in &mut combined {
            *x = roundFinitePrecisionErrors(1. - *x)
        }
        Ok(Self {
            filters,
            filterIndices,
            alleleProbabilitiesByFilter: rows,
            probabilitiesByTypeAndAllele: groups,
            combinedErrorProbabilitiesByAllele: combined,
        })
    }
    pub fn getCombinedErrorProbabilities(&self) -> &[f64] {
        &self.combinedErrorProbabilitiesByAllele
    }
    fn byType(&self, kind: ErrorType) -> Option<&[f64]> {
        self.probabilitiesByTypeAndAllele
            .iter()
            .find(|(k, _)| *k == kind)
            .map(|(_, v)| v.as_slice())
    }
    pub fn getTechnicalArtifactProbabilities(&self) -> Option<&[f64]> {
        self.byType(ErrorType::ARTIFACT)
    }
    pub fn getNonSomaticProbabilities(&self) -> Option<&[f64]> {
        self.byType(ErrorType::NON_SOMATIC)
    }
    pub fn getProbabilitiesByFilter(&self) -> &[Row<'a>] {
        &self.alleleProbabilitiesByFilter
    }
    fn getPartitionedProbabilitiesByFilter(
        &self,
        variantOnly: bool,
    ) -> impl Iterator<Item = &Row<'a>> {
        self.alleleProbabilitiesByFilter
            .iter()
            .filter(move |(f, _)| f.isVariantFilter() == variantOnly)
    }
    pub fn getProbabilitiesForAlleleFilters(&self) -> impl Iterator<Item = &Row<'a>> {
        self.getPartitionedProbabilitiesByFilter(false)
    }
    pub fn getProbabilitiesForVariantFilters(
        &self,
    ) -> impl Iterator<Item = (Filter<'a>, f64)> + '_ {
        self.getPartitionedProbabilitiesByFilter(true)
            .filter_map(|(f, v)| v.first().map(|&x| (*f, x)))
    }
}

pub fn transpose<T>(list: Vec<Vec<T>>) -> HtsResult<Vec<Vec<T>>> {
    let width = list.first().map_or(0, Vec::len);
    if list.iter().any(|v| v.len() != width) {
        return Err(dimensionError());
    }
    let mut columns = (0..width)
        .map(|_| Vec::with_capacity(list.len()))
        .collect::<Vec<_>>();
    for row in list {
        for (column, x) in columns.iter_mut().zip(row) {
            column.push(x);
        }
    }
    Ok(columns)
}
