//! Site-level germline risk from somatic, population and segment evidence.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::Mutect2FilteringEngine as Engine,
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    somatic_clustering_model::{ln, SomaticClusteringModel as Model},
    variant_walker_base_native::internal,
};
use commons_math::distribution::BinomialDistribution;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

use crate::{
    minor_allele_fraction_record_native::{readFromFile, MinorAlleleFractionRecord},
    mutect2_variant_filter::Mutect2VariantFilter,
    natural_log_utils_native::{log1mexp, logSumExpWith, normalizeFromLogToLinearSpace},
    variant_context_getters_native::attributeValueToDoubleArray,
};
use ruhtsjdk::htsjdk::samtools::util::{Locatable, OverlapDetector};
use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10 as pow10;
use rupicard_jdk::java::lang::math::exp_f64;
use std::{
    collections::{hash_map::RandomState, HashMap, HashSet},
    path::PathBuf,
};

const MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT: f64 = 0.9;
const EPSILON: f64 = 1e-10;

// A table row has object identity in the original implementation. Equal MAFs
// and equal intervals must not merge distinct rows in the overlap set.
struct TumorSegments {
    records: Vec<MinorAlleleFractionRecord>,
    detector: OverlapDetector<usize>,
    selectionHasher: RandomState,
}
impl TumorSegments {
    fn new(records: Vec<MinorAlleleFractionRecord>) -> HtsResult<Self> {
        let mut detector = OverlapDetector::new(0, 0);
        for (id, record) in records.iter().enumerate() {
            detector.addLhs(id, &record.interval).map_err(internal)?;
        }
        Ok(Self { records, detector, selectionHasher: RandomState::new() })
    }

    fn selectedIdentity(&self, query: &dyn Locatable) -> Option<usize> {
        let hits = self.detector.getOverlaps(query);
        if hits.len() <= 1 {
            return hits.into_iter().next();
        }
        // Original HashSet iteration gives no priority between overlapping rows.
        // Reuse one table's hash state and construction order so the same set of
        // row identities selects the same row throughout all filtering passes.
        // Sorting only stabilizes set construction; selection is still by set
        // iteration, not by row number, coordinate, or MAF. This does not emulate
        // JVM object identity hashes or promise the same choice as a JVM run.
        let mut identities: Vec<_> = hits.into_iter().collect();
        identities.sort_unstable();
        let mut stableSet = HashSet::with_capacity_and_hasher(
            identities.len(), self.selectionHasher.clone(),
        );
        stableSet.extend(identities);
        stableSet.into_iter().next()
    }

    fn minorAlleleFraction(&self, query: &dyn Locatable) -> f64 {
        self.selectedIdentity(query)
            .map(|id| self.records[id].minorAlleleFraction)
            .unwrap_or(0.5)
    }
}

pub struct GermlineFilter<'a> {
    tumorSegments: HashMap<String, TumorSegments>,
    engine: &'a Engine,
    model: crate::mutect2_filtering_engine_native::ModelSource<'a>,
}
impl<'a> GermlineFilter<'a> {
    pub fn new(
        tumorSegmentationTables: &[PathBuf],
        engine: &'a Engine,
        model: &'a Model,
    ) -> HtsResult<Self> {
        Self::withModel(tumorSegmentationTables, engine,
            crate::mutect2_filtering_engine_native::ModelSource::Borrowed(model))
    }
    pub fn withLearningModel(tumorSegmentationTables: &[PathBuf], engine: &'a Engine,
        model: &'a std::cell::RefCell<Model>) -> HtsResult<Self> {
        Self::withModel(tumorSegmentationTables, engine,
            crate::mutect2_filtering_engine_native::ModelSource::Learning(model))
    }
    fn withModel(tumorSegmentationTables: &[PathBuf], engine: &'a Engine,
        model: crate::mutect2_filtering_engine_native::ModelSource<'a>) -> HtsResult<Self> {
        let mut tumorSegments = HashMap::new();
        for path in tumorSegmentationTables {
            let (name, records) = readFromFile(path)?;
            let segments = TumorSegments::new(records)?;
            if let Some(name) = name {
                if tumorSegments.insert(name.clone(), segments).is_some() {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        format!("Duplicate key {name}"),
                    ));
                }
            }
        }
        Ok(Self {
            tumorSegments,
            engine,
            model,
        })
    }
    fn computeMinorAlleleFraction(
        &self,
        vc: &VariantContext,
        alleleCounts: &[i32],
    ) -> HtsResult<f64> {
        let mut sum = 0.;
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.engine.isTumor(g) {
                continue;
            }
            let mut maf = 0.5;
            if let Some(segments) = g.getSampleName().and_then(|k| self.tumorSegments.get(k)) {
                maf = segments.minorAlleleFraction(vc);
            }
            let depths = g.getAD().ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "the input array cannot be null",
                )
            })?;
            sum += maf * (depths.iter().copied().map(i64::from).sum::<i64>() as f64);
        }
        Ok(sum / (alleleCounts.iter().copied().map(i64::from).sum::<i64>() as f64))
    }
    pub fn germlineProbability(
        normalLogOdds: f64,
        hetOdds: f64,
        homAltOdds: f64,
        populationAF: f64,
        logPriorSomatic: f64,
    ) -> HtsResult<f64> {
        let p = populationAF;
        let nonSomatic = log1mexp(logPriorSomatic, exp_f64);
        let het = ln(2. * p * (1. - p)) + hetOdds + normalLogOdds + nonSomatic;
        let hom = ln(p * p) + homAltOdds + normalLogOdds + nonSomatic;
        let germline = logSumExpWith(&[het, hom], ln)?;
        let somatic = ln((1. - p) * (1. - p)) + logPriorSomatic;
        let mut post = [germline, somatic];
        normalizeFromLogToLinearSpace(&mut post, ln)?;
        Ok(post[0])
    }
}

impl Mutect2Filter for GermlineFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::NON_SOMATIC
    }
    fn filterName(&self) -> &'static str {
        keys::GERMLINE_RISK_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        Some(keys::GERMLINE_QUAL_KEY)
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[keys::TUMOR_LOG_10_ODDS_KEY, keys::POPULATION_AF_KEY]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        crate::mutect2_variant_filter::errorProbabilities(self, vc)
    }
}

fn index<T: Copy>(values: &[T], i: usize) -> HtsResult<T> {
    values.get(i).copied().ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", values.len()),
        )
    })
}
impl Mutect2VariantFilter for GermlineFilter<'_> {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        let lods = Engine::getTumorLogOdds(vc)?.ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "the input array cannot be null",
            )
        })?;
        if lods.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "array may not be empty",
            ));
        }
        let mut max = 0;
        for i in 1..lods.len() {
            if lods[i] > lods[max] {
                max = i
            }
        }
        let get = |k: &str| attributeValueToDoubleArray(vc.getAttribute(k), k, -1.);
        let normal = if vc.hasAttribute(keys::NORMAL_LOG_10_ODDS_KEY) {
            get(keys::NORMAL_LOG_10_ODDS_KEY)?
        } else {
            None
        };
        let pop = get(keys::POPULATION_AF_KEY)?.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                "Missing population frequencies",
            )
        })?;
        let populationAF = pow10(-index(&pop, max)?);
        if populationAF < EPSILON {
            return Ok(0.);
        }
        if populationAF > 1. - EPSILON {
            return Ok(1.);
        }
        let counts = self.engine.sumADsOverSamples(vc, true, false)?;
        let n = counts.iter().copied().map(i64::from).sum::<i64>() as i32;
        if n == 0 {
            return Ok(0.);
        }
        let alt = index(&counts, max + 1)?;
        let fraction = index(&self.engine.weightedAverageOfTumorAFs(vc)?, max)?;
        let maf = self.computeMinorAlleleFraction(vc, &counts)?;
        let logProbability = |p| {
            BinomialDistribution::new(n, p)
                .map(|b| b.log_probability_35(alt))
                .map_err(internal)
        };
        let logGermline = -std::f64::consts::LN_2
            + logSumExpWith(&[logProbability(maf)?, logProbability(1. - maf)?], ln)?;
        let hetOdds = logGermline - self.model.logLikelihoodGivenSomatic(n, alt)?;
        let homAltOdds = if fraction < MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT {
            f64::NEG_INFINITY
        } else {
            0.
        };
        let normalLod = if let Some(lods) = normal {
            index(&lods, max)? * std::f64::consts::LN_10
        } else {
            0.
        };
        Self::germlineProbability(
            -normalLod,
            hetOdds,
            homAltOdds,
            populationAF,
            self.model.getLogPriorOfSomaticVariant(vc, max)?,
        )
    }
}

#[cfg(test)]
mod overlap_identity_tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::util::Interval;

    fn record(start: i32, end: i32, maf: f64) -> MinorAlleleFractionRecord {
        MinorAlleleFractionRecord {
            interval: Interval::new("chrSynthetic", start, end),
            minorAlleleFraction: maf,
        }
    }

    #[test]
    fn segment_overlap_preserves_equal_row_identities() {
        let table = TumorSegments::new((0..3).map(|_| record(1, 100, 0.2)).collect()).unwrap();
        let query = Interval::new("chrSynthetic", 60, 60);
        assert_eq!(table.detector.getOverlaps(&query), HashSet::from([0, 1, 2]));
        assert_eq!(table.minorAlleleFraction(&query), 0.2);
        assert_eq!(table.minorAlleleFraction(&Interval::new("chrSynthetic", 101, 101)), 0.5);
        assert_eq!(table.minorAlleleFraction(&Interval::new("other", 60, 60)), 0.5);
    }

    #[test]
    fn segment_overlap_selection_stays_stable_across_passes_and_set_sizes() {
        for count in [1, 2, 3, 7, 8, 15, 16, 31, 32, 63, 64, 127] {
            let mut records: Vec<_> = (0..count).map(|i| record(1, 100, (i + 1) as f64 / 300.0)).collect();
            records.extend((0..count).map(|i| record(201, 300, (i + 1) as f64 / 300.0)));
            let table = TumorSegments::new(records).unwrap();
            let first = Interval::new("chrSynthetic", 10, 20);
            let same = Interval::new("chrSynthetic", 70, 80);
            let second = Interval::new("chrSynthetic", 210, 220);
            let first_id = table.selectedIdentity(&first).unwrap();
            let second_id = table.selectedIdentity(&second).unwrap();
            assert!(first_id < count);
            assert!((count..2 * count).contains(&second_id));
            assert_eq!(table.detector.getOverlaps(&first), (0..count).collect());
            assert_eq!(table.detector.getOverlaps(&second), (count..2 * count).collect());
            for _pass in 0..4 {
                for _repeat in 0..16 {
                    assert_eq!(table.selectedIdentity(&first), Some(first_id));
                    assert_eq!(table.selectedIdentity(&same), Some(first_id));
                    assert_eq!(table.selectedIdentity(&second), Some(second_id));
                    assert_eq!(table.minorAlleleFraction(&same).to_bits(), table.records[first_id].minorAlleleFraction.to_bits());
                }
            }
        }
    }

    #[test]
    fn segment_overlap_choice_probe() {
        let permutations = [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
        let overlap = [("A",1,100,0.12),("B",40,80,0.3),("C",50,120,0.45)];
        let equal = [("A",1,100,0.2),("B",1,100,0.2),("C",1,100,0.2)];
        let adjacent = [("A",1,49,0.12),("B",50,100,0.3),("C",200,250,0.45)];
        let run = |name: &str, definitions: &[(&str,i32,i32,f64);3], order: [usize;3], start, end| {
            let table = TumorSegments::new(order.iter().map(|&i| {
                let (_,s,e,m) = definitions[i]; record(s,e,m)
            }).collect()).unwrap();
            let query = Interval::new("chrSynthetic",start,end);
            let expected: HashSet<_> = order.iter().enumerate().filter_map(|(id,&i)| {
                let (_,s,e,_) = definitions[i]; (s <= end && e >= start).then_some(id)
            }).collect();
            let selected = table.selectedIdentity(&query);
            for repeat in 0..8 {
                assert_eq!(table.detector.getOverlaps(&query), expected);
                assert_eq!(table.selectedIdentity(&query), selected);
                assert!(selected.map(|id| expected.contains(&id)).unwrap_or(expected.is_empty()));
                let mut members: Vec<_> = expected.iter().map(|&id| {
                    format!("{}:{:016x}",definitions[order[id]].0,table.records[id].minorAlleleFraction.to_bits())
                }).collect();
                members.sort();
                let label = selected.map(|id| definitions[order[id]].0).unwrap_or("NONE");
                println!("OVL\t{name}\t[{},{},{}]\t{repeat}\tstd::collections::HashSet\t{}\t{label}\t{:016x}",
                    order[0],order[1],order[2],members.join(","),table.minorAlleleFraction(&query).to_bits());
            }
        };
        for p in permutations {
            run("three-overlaps",&overlap,p,60,60);
            run("only-first-range",&overlap,p,10,10);
            run("no-hit",&overlap,p,200,200);
        }
        for p in permutations { run("equal-values-distinct-objects",&equal,p,60,60); }
        for p in permutations {
            run("adjacent-point",&adjacent,p,49,49);
            run("adjacent-spanning",&adjacent,p,49,50);
        }
    }
}
