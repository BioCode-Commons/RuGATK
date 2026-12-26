//! Pileup genotyping with and without a matched normal.
#![allow(non_snake_case)]
use crate::{
    allelic_count::AllelicCount,
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    failure::HtsResult,
    gatk_tool_native::sequences,
    locatable_metadata::LocatableMetadata,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_interval::SimpleInterval,
    simple_interval_collection::SimpleIntervalCollection,
    variant_walker::native::user,
};
use commons_math::special::{natural_log, regularized_beta_35 as regularized_beta};
use ruhtsjdk::htsjdk::samtools::util::{Interval, OverlapDetector};
use std::collections::HashMap;

pub struct NaiveHeterozygousPileupGenotypingResult {
    hetAllelicCountsPerSample: Vec<AllelicCountCollection>,
    hetNormalAllelicCounts: Option<AllelicCountCollection>,
}

impl NaiveHeterozygousPileupGenotypingResult {
    fn new(
        hetAllelicCountsPerSample: Vec<AllelicCountCollection>,
        hetNormalAllelicCounts: Option<AllelicCountCollection>,
    ) -> HtsResult<Self> {
        validateSites(
            &hetAllelicCountsPerSample,
            hetNormalAllelicCounts.as_ref(),
            None,
        )?;
        Ok(Self {
            hetAllelicCountsPerSample,
            hetNormalAllelicCounts,
        })
    }

    pub fn getHetAllelicCountsPerSample(&self) -> &[AllelicCountCollection] {
        &self.hetAllelicCountsPerSample
    }
    pub fn getHetNormalAllelicCounts(&self) -> Option<&AllelicCountCollection> {
        self.hetNormalAllelicCounts.as_ref()
    }
}

fn validateSites(
    samples: &[AllelicCountCollection],
    normal: Option<&AllelicCountCollection>,
    intervals: Option<&SimpleIntervalCollection>,
) -> HtsResult<()> {
    let (first, remaining) = samples.split_first().ok_or_else(|| {
        illegalArgument("The collection is empty: collection must not be null or empty.")
    })?;
    let others = remaining.iter().chain(normal);
    for sample in others.clone() {
        if !sample
            .getRecords()
            .iter()
            .map(AllelicCount::getInterval)
            .eq(first.getRecords().iter().map(AllelicCount::getInterval))
        {
            return Err(illegalArgument(
                "Allelic-count sites must be identical across all samples.",
            ));
        }
    }
    // CopyNumberArgumentValidationUtils.getValidatedSequenceDictionary compares
    // adjacent dictionaries. Unlike differing sites this is only a warning.
    let mut previous = sequences(first.getMetadata().getSequenceDictionary())?;
    for dict in others
        .map(|s| s.getMetadata().getSequenceDictionary())
        .chain(intervals.map(|v| v.getMetadata().getSequenceDictionary()))
    {
        let current = sequences(dict)?;
        if compareDictionaries(&previous, &current, true)
            != SequenceDictionaryCompatibility::IDENTICAL
        {
            eprintln!("WARN  CopyNumberArgumentValidationUtils - Sequence dictionaries do not match across all inputs.");
            break;
        }
        previous = current;
    }
    Ok(())
}

fn detector(intervals: &[SimpleInterval]) -> HtsResult<OverlapDetector<usize>> {
    let mut detector = OverlapDetector::new(0, 0);
    for (i, s) in intervals.iter().enumerate() {
        detector
            .addLhs(i, &Interval::new(s.getContig(), s.getStart(), s.getEnd()))
            .map_err(user)?;
    }
    Ok(detector)
}

pub fn genotypeHets(
    allelicCountsPerSample: &[AllelicCountCollection],
    normalAllelicCounts: Option<&AllelicCountCollection>,
    copyRatioIntervals: &SimpleIntervalCollection,
    minTotalAlleleCountCase: i32,
    minTotalAlleleCountNormal: i32,
    genotypingHomozygousLogRatioThreshold: f64,
    genotypingBaseErrorRate: f64,
) -> HtsResult<NaiveHeterozygousPileupGenotypingResult> {
    if allelicCountsPerSample.is_empty() {
        return Err(illegalArgument(
            "The collection is empty: collection must not be null or empty.",
        ));
    }
    if minTotalAlleleCountCase < 0 {
        return Err(illegalArgument(
            "Minimum total allele count for the case sample must be positive or zero.",
        ));
    }
    if minTotalAlleleCountNormal < 0 {
        return Err(illegalArgument(
            "Minimum total allele count for the normal sample must be positive or zero.",
        ));
    }
    if !genotypingHomozygousLogRatioThreshold.is_finite() {
        return Err(illegalArgument(
            "Genotyping homozygous log-ratio threshold must be finite.",
        ));
    }
    if !(0.0..=1.0).contains(&genotypingBaseErrorRate) {
        return Err(illegalArgument(
            "Genotyping base-error rate must be in [0, 1].",
        ));
    }
    validateSites(
        allelicCountsPerSample,
        normalAllelicCounts,
        Some(copyRatioIntervals),
    )?;

    let coverage = if copyRatioIntervals.size() > 0 {
        Some(detector(copyRatioIntervals.getIntervals())?)
    } else {
        None
    };
    let filter =
        |sample: &AllelicCountCollection, minimum, normal: Option<&OverlapDetector<usize>>| {
            let mut records = filterByTotalCount(sample, minimum);
            if let Some(intervals) = &coverage {
                filterByOverlap(&mut records, intervals);
            }
            if let Some(hets) = normal {
                filterByOverlap(&mut records, hets);
            } else {
                filterByHeterozygosity(
                    &mut records,
                    genotypingHomozygousLogRatioThreshold,
                    genotypingBaseErrorRate,
                )?;
            }
            AllelicCountCollection::new(sample.getMetadata().clone(), records)
        };
    let hetNormalAllelicCounts = normalAllelicCounts
        .map(|normal| filter(normal, minTotalAlleleCountNormal, None))
        .transpose()?;
    // A supplied normal with no heterozygotes filters every case site out.
    let normalSites = hetNormalAllelicCounts
        .as_ref()
        .map(AllelicCountCollection::getOverlapDetector)
        .transpose()?;
    let mut hetAllelicCountsPerSample = allelicCountsPerSample
        .iter()
        .map(|sample| filter(sample, minTotalAlleleCountCase, normalSites.as_ref()))
        .collect::<HtsResult<Vec<_>>>()?;
    if hetAllelicCountsPerSample.len() > 1 {
        let mut counts: HashMap<&SimpleInterval, usize> = HashMap::new();
        for sample in &hetAllelicCountsPerSample {
            for count in sample.getRecords() {
                *counts.entry(count.getInterval()).or_default() += 1;
            }
        }
        let common = counts
            .into_iter()
            .filter_map(|(site, n)| (n == hetAllelicCountsPerSample.len()).then(|| site.clone()))
            .collect();
        let intersection =
            SimpleIntervalCollection::new(hetAllelicCountsPerSample[0].getMetadata(), common)?;
        let commonSites = detector(intersection.getIntervals())?;
        for sample in &mut hetAllelicCountsPerSample {
            let mut records = sample.getRecords().to_vec();
            filterByOverlap(&mut records, &commonSites);
            *sample = AllelicCountCollection::new(sample.getMetadata().clone(), records)?;
        }
    }
    NaiveHeterozygousPileupGenotypingResult::new(hetAllelicCountsPerSample, hetNormalAllelicCounts)
}

fn filterByTotalCount(sample: &AllelicCountCollection, minimum: i32) -> Vec<AllelicCount> {
    sample
        .getRecords()
        .iter()
        .filter(|ac| minimum == 0 || ac.getTotalReadCount() >= minimum)
        .cloned()
        .collect()
}

fn filterByOverlap(records: &mut Vec<AllelicCount>, intervals: &OverlapDetector<usize>) {
    records.retain(|ac| {
        intervals.overlapsAny(&Interval::new(ac.getContig(), ac.getStart(), ac.getEnd()))
    });
}

fn filterByHeterozygosity(
    records: &mut Vec<AllelicCount>,
    threshold: f64,
    error: f64,
) -> HtsResult<()> {
    let mut retained = Vec::with_capacity(records.len());
    for count in records.drain(..) {
        if calculateHomozygousLogRatio(&count, error)? < threshold {
            retained.push(count);
        }
    }
    *records = retained;
    Ok(())
}

/// The beta sums and differences must round before taking logarithms.
/// Reassociating terms can change a near-zero homozygous likelihood.
pub fn calculateHomozygousLogRatio(
    allelicCount: &AllelicCount,
    genotypingBaseErrorRate: f64,
) -> HtsResult<f64> {
    let r = allelicCount.getRefReadCount();
    let n = allelicCount.getTotalReadCount();
    let a = r.wrapping_add(1);
    let b = n.wrapping_sub(r).wrapping_add(1);
    if a <= 0 || b <= 0 {
        return Ok(f64::NAN);
    }
    let beta = |x| regularized_beta(x, a as u32, b as u32).map_err(illegalArgument);
    let betaAll = beta(1.0)?;
    let betaError = beta(genotypingBaseErrorRate)?;
    let betaOneMinusError = beta(1.0 - genotypingBaseErrorRate)?;
    let betaHom = betaError + betaAll - betaOneMinusError;
    let betaHet = betaOneMinusError - betaError;
    Ok(natural_log(betaHom) - natural_log(betaHet))
}
