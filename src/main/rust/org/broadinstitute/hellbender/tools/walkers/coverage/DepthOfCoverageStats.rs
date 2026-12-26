//! Per-identifier cumulative and interval counters from DepthOfCoverageStats.java.
#![allow(non_snake_case)]
use crate::coverage_utils::BaseCounts;

pub(crate) struct DepthOfCoverageStats {
    granularHistogramBySample: Vec<Vec<i64>>,
    totalCoverages: Vec<i64>,
    binLeftEndpoints: Vec<i32>,
    locusCoverageCounts: Vec<Vec<i64>>,
    nLoci: i64,
    totalDepthOfCoverage: i64,
    includeDeletions: bool,
    locusHistogram: Vec<usize>,
}

impl DepthOfCoverageStats {
    pub(crate) fn new(
        leftEndpoints: &[i32], includeDeletions: bool, dontComputeLocusTable: bool, sampleCount: usize,
    ) -> Self {
        let mut stats = Self {
            granularHistogramBySample: Vec::with_capacity(sampleCount),
            totalCoverages: Vec::with_capacity(sampleCount),
            binLeftEndpoints: leftEndpoints.to_owned(),
            locusCoverageCounts: Vec::new(), nLoci: 0, totalDepthOfCoverage: 0,
            includeDeletions, locusHistogram: Vec::new(),
        };
        for _ in 0..sampleCount {
            stats.initializeSample();
        }
        if !dontComputeLocusTable {
            stats.initializeLocusCounts();
        }
        stats
    }

    fn initializeSample(&mut self) {
        self.granularHistogramBySample.push(vec![0; self.binLeftEndpoints.len() + 1]);
        self.totalCoverages.push(0);
    }

    fn initializeLocusCounts(&mut self) {
        let n = self.binLeftEndpoints.len() + 1;
        self.locusCoverageCounts = vec![vec![0; n]; self.totalCoverages.len()];
        self.locusHistogram = vec![0; n];
    }

    fn updateSample(&mut self, sample: usize, depth: i32) -> usize {
        let threshold = self.binLeftEndpoints.partition_point(|&b| b <= depth);
        self.totalCoverages[sample] += i64::from(depth);
        self.granularHistogramBySample[sample][threshold] += 1;
        threshold
    }

    pub(crate) fn update(&mut self, countsBySample: &[BaseCounts]) {
        let mut totalLocusDepth = 0_i32;
        let mut maxBin = 0;
        for (sample, counts) in countsBySample.iter().enumerate() {
            let depth = counts.total(self.includeDeletions);
            let threshold = self.updateSample(sample, depth);
            totalLocusDepth = totalLocusDepth.wrapping_add(depth);
            if !self.locusHistogram.is_empty() {
                maxBin = maxBin.max(threshold);
                for n in &mut self.locusHistogram[..=threshold] {
                    *n += 1;
                }
            }
        }
        if !self.locusHistogram.is_empty() {
            self.updateLocusCounts(maxBin);
        }
        self.nLoci += 1;
        self.totalDepthOfCoverage += i64::from(totalLocusDepth);
    }

    fn updateLocusCounts(&mut self, maxBin: usize) {
        for (bin, n) in self.locusHistogram[..=maxBin].iter_mut().enumerate() {
            for row in &mut self.locusCoverageCounts[..*n] {
                row[bin] += 1;
            }
            *n = 0;
        }
    }

    pub(crate) fn getHistograms(&self) -> &[Vec<i64>] { &self.granularHistogramBySample }
    pub(crate) fn getLocusCounts(&self) -> &[Vec<i64>] { &self.locusCoverageCounts }
    pub(crate) fn getEndpoints(&self) -> &[i32] { &self.binLeftEndpoints }
    pub(crate) fn getMeans(&self, sample: usize) -> f64 {
        self.totalCoverages[sample] as f64 / self.getTotalLoci() as f64
    }
    pub(crate) fn getTotals(&self) -> &[i64] { &self.totalCoverages }
    pub(crate) fn getTotalLoci(&self) -> i64 { self.nLoci }
    pub(crate) fn getTotalMeanCoverage(&self) -> f64 {
        self.totalDepthOfCoverage as f64 / self.getTotalLoci() as f64
    }
    pub(crate) fn getTotalCoverage(&self) -> i64 { self.totalDepthOfCoverage }
    pub(crate) fn getCoverageProportions(&self, sample: usize) -> Vec<f64> {
        let hist = &self.granularHistogramBySample[sample];
        let mut distribution = vec![0.0; hist.len()];
        let mut count = 0;
        for (d, v) in distribution.iter_mut().zip(hist).rev() {
            count += *v;
            *d = count as f64 / self.getTotalLoci() as f64;
        }
        distribution
    }
    pub(crate) fn value2bin(&self, value: i32) -> usize {
        self.binLeftEndpoints.partition_point(|&v| v <= value).min(self.binLeftEndpoints.len() - 1)
    }
}
