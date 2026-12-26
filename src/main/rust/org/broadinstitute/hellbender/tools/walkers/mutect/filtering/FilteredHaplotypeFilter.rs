//! Phased artifact learning in FilterMutectCalls. A pass only queries
//! probabilities learned in the preceding pass, never its own new evidence.
#![allow(non_snake_case)]
use crate::{
    error_probabilities::ErrorProbabilities,
    failure::HtsResult,
    gatk_vcf_constants as keys,
    mutect2_filter::Mutect2Filter,
    mutect2_filtering_engine_native::Mutect2FilteringEngine,
    mutect2_variant_filter::{self, Mutect2VariantFilter},
    mutect_error_type::ErrorType,
    queryname_sam::exception,
    variant_context_getters_native::getAttributeAsDoubleArray,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantAttribute, VariantContext};
use std::{cell::RefCell, cmp::Ordering, collections::HashMap};

type Phased = HashMap<String, Vec<(i32, f64)>>;
const GERMLINE_PROBABILITY_TO_IGNORE_NORMAL_ARTIFACT: f64 = 0.25;
pub struct FilteredHaplotypeFilter<'a> {
    filteringEngine: &'a Mutect2FilteringEngine,
    maxIntraHaplotypeDistance: f64,
    accumulatingPhasedProbabilities: RefCell<Phased>,
    phasedProbabilities: RefCell<Phased>,
}

fn compare(a: &f64, b: &f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        (false, false) => a.total_cmp(b),
        (x, y) => x.cmp(&y),
    }
}
fn maxAF(g: &Genotype) -> HtsResult<f64> {
    let Some(fractions) = getAttributeAsDoubleArray(g, keys::ALLELE_FRACTION_KEY, 0.)? else {
        return Ok(0.);
    };
    fractions
        .into_iter()
        .reduce(|a, b| if b > a { b } else { a })
        .ok_or_else(|| {
            exception(
                "java.lang.IllegalArgumentException",
                "array may not be empty",
            )
        })
}

impl<'a> FilteredHaplotypeFilter<'a> {
    pub fn new(
        maxIntraHaplotypeDistance: f64,
        filteringEngine: &'a Mutect2FilteringEngine,
    ) -> Self {
        Self {
            filteringEngine,
            maxIntraHaplotypeDistance,
            accumulatingPhasedProbabilities: RefCell::default(),
            phasedProbabilities: RefCell::default(),
        }
    }

    fn makePhasingString(g: &Genotype) -> HtsResult<Option<String>> {
        let get = |key| {
            g.withExtendedAttribute(key, |v| match v {
                None | Some(VariantAttribute::Null) => Ok(None),
                Some(VariantAttribute::String(s)) => Ok(Some(s.clone())),
                _ => Err(exception(
                    "java.lang.ClassCastException",
                    "Expected a String phasing attribute",
                )),
            })
        };
        let pgt = get(keys::HAPLOTYPE_CALLER_PHASING_GT_KEY)?;
        let pid = get(keys::HAPLOTYPE_CALLER_PHASING_ID_KEY)?;
        Ok(pgt.zip(pid).map(|(a, b)| a + &b))
    }
}
impl Mutect2Filter for FilteredHaplotypeFilter<'_> {
    fn isVariantFilter(&self) -> bool {
        true
    }
    fn errorType(&self) -> ErrorType {
        ErrorType::ARTIFACT
    }
    fn filterName(&self) -> &'static str {
        keys::BAD_HAPLOTYPE_FILTER_NAME
    }
    fn phredScaledPosteriorAnnotationName(&self) -> Option<&'static str> {
        None
    }
    fn requiredInfoAnnotations(&self) -> &'static [&'static str] {
        &[]
    }
    fn errorProbabilities(&self, vc: &VariantContext) -> HtsResult<Vec<f64>> {
        mutect2_variant_filter::errorProbabilities(self, vc)
    }
    fn accumulateDataForLearning(
        &self,
        vc: &VariantContext,
        errors: &ErrorProbabilities<'_>,
    ) -> HtsResult<()> {
        let rows = errors.getProbabilitiesByFilter();
        let germline = rows
            .iter()
            .filter(|(f, _)| f.filterName() == keys::GERMLINE_RISK_FILTER_NAME)
            .flat_map(|(_, v)| v.iter().copied())
            .max_by(compare)
            .unwrap_or(0.);
        let ignoreNormal = germline > GERMLINE_PROBABILITY_TO_IGNORE_NORMAL_ARTIFACT;
        let artifact = rows
            .iter()
            .filter(|(f, _)| f.errorType() != ErrorType::NON_SOMATIC)
            .filter(|(f, _)| {
                !ignoreNormal || f.filterName() != keys::ARTIFACT_IN_NORMAL_FILTER_NAME
            })
            .filter(|(f, _)| f.filterName() != self.filterName())
            .flat_map(|(_, v)| v.iter().copied())
            .max_by(compare)
            .unwrap_or(0.);
        for g in vc.getGenotypes().iterator().map_err(internal)? {
            if !self.filteringEngine.isTumor(g) {
                continue;
            }
            if let Some(key) = Self::makePhasingString(g)? {
                self.accumulatingPhasedProbabilities
                    .borrow_mut()
                    .entry(key)
                    .or_default()
                    .push((vc.getStart(), artifact));
            }
        }
        Ok(())
    }
    fn learnParametersAndClearAccumulatedData(&self) -> HtsResult<()> {
        self.phasedProbabilities
            .replace(self.accumulatingPhasedProbabilities.take());
        Ok(())
    }
    fn clearAccumulatedData(&self) {
        self.accumulatingPhasedProbabilities.borrow_mut().clear();
    }
}
impl Mutect2VariantFilter for FilteredHaplotypeFilter<'_> {
    fn calculateErrorProbability(&self, vc: &VariantContext) -> HtsResult<f64> {
        let mut tumors = vc
            .getGenotypes()
            .iterator()
            .map_err(internal)?
            .filter(|g| self.filteringEngine.isTumor(g));
        // Stream.max never invokes its comparator on a single tumor. For a
        // tie the stream keeps the first, not the last, genotype.
        let mut best = tumors
            .next()
            .ok_or_else(|| exception("java.util.NoSuchElementException", "No value present"))?;
        for g in tumors {
            if compare(&maxAF(best)?, &maxAF(g)?).is_lt() {
                best = g;
            }
        }
        let Some(key) = Self::makePhasingString(best)? else {
            return Ok(0.);
        };
        let learned = self.phasedProbabilities.borrow();
        let Some(probs) = learned.get(&key) else {
            return Ok(0.);
        };
        Ok(probs
            .iter()
            .filter(|(p, _)| {
                f64::from(p.wrapping_sub(vc.getStart()).wrapping_abs())
                    <= self.maxIntraHaplotypeDistance
            })
            .map(|(_, q)| *q)
            .max_by(compare)
            .unwrap_or(0.))
    }
}
