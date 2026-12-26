//! Final-pass aggregate and per-filter counts. Input identity is by filter
//! instance in its original list, not by the potentially repeated display name.
#![allow(non_snake_case)]
use crate::{
    error_probabilities::ErrorProbabilities, failure::HtsResult, filter_stats::FilterStats,
    mutect2_filter::Mutect2Filter, mutect2_filtering_engine_native::EPSILON,
    queryname_sam::exception,
};
use std::path::Path;

pub struct FilteringOutputStats<'a> {
    pass: i32,
    TPs: f64,
    FPs: f64,
    FNs: f64,
    filterFPs: Vec<f64>,
    filterFNs: Vec<f64>,
    filters: &'a [Box<dyn Mutect2Filter + 'a>],
}
impl<'a> FilteringOutputStats<'a> {
    pub fn new(filters: &'a [Box<dyn Mutect2Filter + 'a>]) -> Self {
        Self {
            pass: 0,
            TPs: 0.,
            FPs: 0.,
            FNs: 0.,
            filterFPs: vec![0.; filters.len()],
            filterFNs: vec![0.; filters.len()],
            filters,
        }
    }
    pub fn recordCall(&mut self, errors: &ErrorProbabilities<'_>, threshold: f64) -> HtsResult<()> {
        if !std::ptr::eq(self.filters, errors.filters) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Filter counts require the same filter list",
            ));
        }
        let probabilities = errors.getCombinedErrorProbabilities();
        for &p in probabilities {
            if p > threshold {
                self.FNs += 1. - p;
            } else {
                self.pass = self.pass.wrapping_add(1);
                self.FPs += p;
                self.TPs += 1. - p;
            }
        }
        for (i, &p) in probabilities.iter().enumerate() {
            let filtered = p > threshold;
            for (&k, (_, v)) in errors
                .filterIndices
                .iter()
                .zip(errors.getProbabilitiesByFilter())
            {
                let alleleProb = v[i];
                if alleleProb > EPSILON && alleleProb > threshold - EPSILON {
                    self.filterFNs[k] += 1. - p;
                } else if !filtered {
                    self.filterFPs[k] += alleleProb;
                }
            }
        }
        Ok(())
    }
    pub fn writeFilteringStats(
        &self,
        filteringStats: &Path,
        threshold: f64,
        clusteringMetadata: &[(String, String)],
    ) -> HtsResult<()> {
        let totalTrueVariants = self.TPs + self.FNs;
        let pass = f64::from(self.pass);
        let stats = self
            .filters
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                let (fp, fn_) = (self.filterFPs[i], self.filterFNs[i]);
                (fp > 0. || fn_ > 0.).then(|| {
                    FilterStats::new(f.filterName(), fp, fp / pass, fn_, fn_ / totalTrueVariants)
                })
            })
            .collect::<Vec<_>>();
        FilterStats::writeM2FilterSummary(
            &stats,
            filteringStats,
            clusteringMetadata,
            threshold,
            pass,
            self.TPs,
            self.FPs,
            self.FNs,
        )
    }
    pub fn clear(&mut self) {
        self.pass = 0;
        self.TPs = 0.;
        self.FPs = 0.;
        self.FNs = 0.;
        self.filterFPs.fill(0.);
        self.filterFNs.fill(0.);
    }
}
