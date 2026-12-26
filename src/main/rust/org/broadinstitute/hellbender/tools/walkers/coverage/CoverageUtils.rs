//! Per-read-group counting, histogram boundaries and cumulative metrics.
#![allow(non_snake_case)]
use crate::{
    base_utils::{simpleBaseToBaseIndex, Base},
    depth_of_coverage_stats::DepthOfCoverageStats,
    doc_output_type::Partition,
    failure::{Failure, HtsResult},
    locus_walker_context::LocusWalkerContext,
    math_utils_native::reciprocalEstimate,
    queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord};
use rupicard_jdk::java::lang::math;
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;

#[derive(Clone, Copy, Default)]
pub(crate) struct BaseCounts(pub(crate) [i32; 6]);

impl BaseCounts {
    pub(crate) fn total(&self, includeDeletions: bool) -> i32 {
        let n = if includeDeletions {6} else {5};
        self.0[..n].iter().copied().fold(0i32, i32::wrapping_add)
    }
}

pub(crate) struct PartitionCounts {
    pub(crate) partition: Partition,
    pub(crate) names: Vec<String>,
    pub(crate) nullIdentifier: bool,
    pub(crate) counts: Vec<BaseCounts>,
    sampleByGroup: Vec<usize>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum CountPileupType {
    Reads,
    Fragments,
    FragmentsRequireSameBase,
}

pub(crate) fn getTypeID(rg: &SAMReadGroupRecord, p: Partition) -> String {
    let sample = rg.getSample().unwrap_or("null");
    let platform = rg.getPlatform().unwrap_or("null");
    let center = rg.getSequencingCenter().unwrap_or("null");
    match p {
        Partition::readgroup => format!("{sample}_rg_{}", rg.getReadGroupId().unwrap_or("null")),
        Partition::sample => sample.to_owned(),
        Partition::library => rg.getLibrary().unwrap_or("null").to_owned(),
        Partition::platform => platform.to_owned(),
        Partition::center => center.to_owned(),
        Partition::sample_by_platform => format!("{sample}_pl_{platform}"),
        Partition::sample_by_center => format!("{sample}_cn_{center}"),
        Partition::sample_by_platform_by_center => format!("{sample}_pl_{platform}_cn_{center}"),
    }
}

impl PartitionCounts {
    pub(crate) fn new(header: &SAMFileHeader, partition: Partition) -> HtsResult<Self> {
        let mut byGroup = Vec::new();
        let mut nullIdentifier = false;
        for rg in header.getReadGroups() {
            if match partition {
                Partition::library => rg.getLibrary().is_none(),
                Partition::platform => rg.getPlatform().is_none(),
                Partition::center => rg.getSequencingCenter().is_none(),
                Partition::sample => rg.getSample().is_none(),
                _ => false,
            } {
                nullIdentifier = true;
            }
            byGroup.push(getTypeID(rg, partition));
        }
        let mut names = byGroup.clone();
        names.sort_by(|a,b| a.encode_utf16().cmp(b.encode_utf16()));
        names.dedup();
        if nullIdentifier && names.len() > 1 {
            return Err(Failure(69, "Mixed null and non-null read group partition identifiers.".into()));
        }
        let sampleByGroup = byGroup.iter().map(|x| {
            names.binary_search_by(|name| name.encode_utf16().cmp(x.encode_utf16()))
                .expect("Every header group has a partition key")
        }).collect();
        let counts = vec![BaseCounts::default(); names.len()];
        Ok(Self { partition, names, counts, sampleByGroup, nullIdentifier })
    }
}

pub(crate) fn getBaseCountsByPartition(
    context: &LocusWalkerContext, minBaseQ: i32, maxBaseQ: i32, countType: CountPileupType,
    partitions: &mut [PartitionCounts], includeDeletions: bool,
) -> HtsResult<()> {
    if countType != CountPileupType::Reads {
        return Err(exception("java.lang.UnsupportedOperationException",
            "Fragment based counting is currently unsupported"));
    }
    for p in partitions.iter_mut() {
        p.counts.fill(BaseCounts::default());
    }
    // Map each read group to the corresponding header keys once at startup.
    // Integer increments commute, so a second temporary map per site is redundant.
    for e in context.getAlignmentContext() {
        let b = if e.deletion {
            if !includeDeletions { continue; }
            Base::D as usize
        } else {
            let qual = i32::from(e.quality as i8);
            if qual < minBaseQ || qual > maxBaseQ { continue; }
            // BaseUtils.basesAreEqual compares simple indices, including -1.
            let index = simpleBaseToBaseIndex(e.base);
            if index < 0 { Base::N as usize } else { index as usize }
        };
        let rg = e.read.as_ref().and_then(|r| r.group)
            .ok_or_else(|| exception("java.lang.IllegalArgumentException", "Missing read group information"))?;
        for p in partitions.iter_mut() {
            let id = p.sampleByGroup[rg];
            p.counts[id].0[b] += 1;
        }
    }
    Ok(())
}

pub(crate) fn calculateCoverageHistogramBinEndpoints(
    lower: i32, upper: i32, nBins: i32,
) -> HtsResult<Vec<i32>> {
    if nBins > upper - lower || lower < 1 {
        return Err(user("Bad input: the start must be at least 1 and the number of bins may not exceed stop - start"));
    }
    let mut left = vec![lower; nBins as usize + 1];
    if nBins >= 2 {
        let length = upper - lower;
        let scale = math::log10_with_reciprocal(f64::from(length), reciprocalEstimate)
            / f64::from(nBins);
        for i in 1..nBins as usize {
            let exponent = (i as f64 - 1.0) * scale;
            let previous = left[i-1] + 1;
            let value = probability_pow10(exponent);
            let floor = math::floor_f64(value);
            // The Java iterator uses the next unused integer when this
            // rounded endpoint would duplicate the preceding endpoint.
            left[i] = previous.max(lower + floor as i32);
        }
    }
    left[nBins as usize] = upper;
    Ok(left)
}

pub(crate) fn updateTargetTable(table: &mut [Vec<i32>], stats: &DepthOfCoverageStats) {
    let mut levels = vec![0_usize; stats.getEndpoints().len() + 1];
    for hist in stats.getHistograms() {
        let median = getQuantile(hist, 0.5);
        for n in &mut levels[..=median] { *n += 1; }
    }
    for (bin, n) in levels.into_iter().enumerate() {
        for row in &mut table[..n] { row[bin] += 1; }
    }
}

pub(crate) fn getPctBasesAbove(histogram: &[i64], bin: usize) -> f64 {
    let above: i64 = histogram[bin..].iter().sum();
    let below: i64 = histogram[..bin].iter().sum();
    100.0 * (above as f64) / ((above + below) as f64)
}

pub(crate) fn getQuantile(histogram: &[i64], prop: f64) -> usize {
    let total: i64 = histogram.iter().sum();
    let mut count = 0;
    for (i, &n) in histogram.iter().enumerate() {
        count += n;
        if count as f64 >= prop * (total as f64) {
            return i;
        }
    }
    0
}
