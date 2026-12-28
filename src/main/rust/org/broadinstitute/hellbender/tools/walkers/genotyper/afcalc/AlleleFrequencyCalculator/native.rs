//! AlleleFrequencyCalculator for merged germline genotypes. A site owns its
//! likelihoods and shares one ordered genotype enumeration per observed ploidy.
#![allow(non_snake_case)]

use crate::{
    af_calculation_result_native::AFCalculationResult,
    failure::{Failure, HtsResult},
    genotype_allele_counts::GenotypeAlleleCounts,
    genotype_index_calculator::native::indexOfFirstGenotypeWithAllele,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeLikelihoods, VariantContext,
};
use rupicard_jdk::java::lang::math::{min_f64, round_f64};

const THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE: f64 = 0.1;

// Math.min(0, x) preserves negative zero and propagates NaN.
#[inline]
pub(crate) fn minimumZero(x: f64) -> f64 {
    min_f64(0.0, x)
}

// The reference count at index zero is discarded by Arrays.copyOfRange.
// Round only the retained counts, narrowing the Java long to int afterwards.
#[inline]
pub(crate) fn integerAltAlleleCounts(alleleCounts: &[f64]) -> Vec<i32> {
    alleleCounts[1..].iter().map(|&x| round_f64(x) as i32).collect()
}

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

/// Only these fields of a sample participate in frequency estimation.
#[derive(Clone, Copy)]
pub struct Sample<'a> {
    pub ploidy: i32,
    pub homRef: bool,
    pub gq: i32,
    pub pl: Option<&'a [i32]>,
}
impl<'a> From<&'a Genotype> for Sample<'a> {
    fn from(g: &'a Genotype) -> Self {
        let pl = g.getPL();
        Self {
            ploidy: g.getPloidy(),
            homRef: pl.is_none() && g.isHomRef(),
            gq: g.getGQ(),
            pl,
        }
    }
}

struct State {
    counts: GenotypeAlleleCounts,
    combination: f64,
    weighted: f64,
}
struct Enumeration {
    ploidy: i32,
    states: Vec<State>,
    logCopies: Vec<f64>,
}
struct Row {
    enumeration: usize,
    fixed: Vec<f64>,
}

// Index sets depend on the allele order and ploidy, never on the sample.
// Keep the same ascending likelihood order as the Java genotype iterator.
struct FinalIndices {
    nonVariant: Vec<usize>,
    absent: Vec<Vec<usize>>,
}

impl FinalIndices {
    fn new(e: &Enumeration, n: usize, span: Option<usize>) -> HtsResult<Self> {
        let mut nonVariant = Vec::new();
        let mut absent = vec![Vec::new(); n];
        for (i, state) in e.states.iter().enumerate() {
            if let Some(del) = span {
                if state
                    .counts
                    .allele_counts()
                    .iter()
                    .all(|&(a, _)| a == 0 || a as usize == del)
                {
                    nonVariant.push(i);
                }
            }
            if state.counts.distinct_allele_count() == 0 {
                return Err(indexError(0, 0));
            }
            state
                .counts
                .for_each_absent_allele_index(n as u32, |a| absent[a as usize].push(i))
                .map_err(error)?;
        }
        Ok(Self { nonVariant, absent })
    }
}

fn indexError(index: usize, length: usize) -> Failure {
    error(format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    ))
}

impl Enumeration {
    fn genotypeCount(ploidy: i32, n: usize) -> HtsResult<usize> {
        let count = indexOfFirstGenotypeWithAllele(ploidy, n as i32).map_err(error)?;
        if count >= i64::from(i32::MAX) {
            return Err(error(format!("java.lang.IllegalArgumentException: the number of genotypes is too large for ploidy {ploidy} and {n} alleles: approx. {count}")));
        }
        Ok(count as usize)
    }

    fn new(ploidy: i32, count: usize, math: Log10Math) -> Self {
        let mut counts = GenotypeAlleleCounts::first(ploidy as u32);
        let log10_e = (math.log10)(std::f64::consts::E);
        let factorials: Vec<_> = (0..=ploidy)
            .map(|i| (math.factorialLog)(i as u32))
            .collect();
        let mut states = Vec::with_capacity(count);
        for i in 0..count {
            if i != 0 {
                counts.increase();
            }
            let sum =
                counts.sum_over_allele_indices_and_counts(|_, copies| factorials[copies as usize]);
            states.push(State {
                counts: counts.clone(),
                combination: (factorials[ploidy as usize] - sum) * log10_e,
                weighted: 0.0,
            });
        }
        let mut logCopies = vec![f64::NEG_INFINITY];
        logCopies.extend((1..=ploidy).map(|n| (math.log10)(f64::from(n))));
        Self {
            ploidy,
            states,
            logCopies,
        }
    }

    fn update(&mut self, frequencies: &[f64]) {
        for state in &mut self.states {
            state.weighted = state
                .counts
                .sum_over_allele_indices_and_counts(|i, c| f64::from(c) * frequencies[i as usize]);
        }
    }

    fn checkLength(pl: Option<&[i32]>, count: usize) -> HtsResult<()> {
        if pl.is_some_and(|p| p.len() != count) {
            return Err(error("java.lang.IllegalStateException: Ploidy, allele count, and genotype likelihoods are inconsistent"));
        }
        Ok(())
    }

    fn prepare(&self, g: Sample, math: Log10Math) -> HtsResult<Vec<f64>> {
        let likelihoods = if let Some(pl) = g.pl {
            GenotypeLikelihoods::fromPLs(pl)
        } else {
            // GenotypeUtils.makeApproximateDiploidLog10LikelihoodsFromGQ
            let factor = round_f64(30.0 / -10.0 / (math.log10)(0.5)) as i32;
            let alt = g.gq.wrapping_mul(factor);
            let pls: Vec<_> = self
                .states
                .iter()
                .map(|s| match s.counts.allele_counts().first() {
                    Some(&(0, 2)) => 0,
                    Some(&(0, 1)) => g.gq,
                    _ => alt,
                })
                .collect();
            GenotypeLikelihoods::fromPLs(&pls)
        };
        let gl = likelihoods
            .getAsVector()
            .map_err(error)?
            .ok_or_else(|| error("Missing likelihood vector"))?;
        Ok(self
            .states
            .iter()
            .zip(gl)
            .map(|(s, p)| s.combination + p)
            .collect())
    }
}

pub struct AlleleFrequencyCalculator {
    refPseudocount: f64,
    snpPseudocount: f64,
    indelPseudocount: f64,
    defaultPloidy: i32,
    math: Log10Math,
}

impl AlleleFrequencyCalculator {
    pub fn new(
        refPseudocount: f64,
        snpPseudocount: f64,
        indelPseudocount: f64,
        defaultPloidy: i32,
        math: Log10Math,
    ) -> Self {
        Self {
            refPseudocount,
            snpPseudocount,
            indelPseudocount,
            defaultPloidy,
            math,
        }
    }
    pub fn makeCalculator(snp: f64, stdev: f64, indel: f64, ploidy: i32, math: Log10Math) -> Self {
        let reference = snp / (stdev * stdev);
        Self::new(reference, snp * reference, indel * reference, ploidy, math)
    }
    /// Exact single-sample biallelic marginalization for activity detection.
    /// The first maximum wins before and after adding the prior, including ties.
    #[cfg(any(feature = "jvm-free", feature = "htsjdk-jni"))]
    pub fn calculateSingleSampleBiallelicNonRefPosterior(
        &self,
        log10GenotypeLikelihoods: &[f64],
        returnZeroIfRefIsMax: bool,
    ) -> HtsResult<f64> {
        use crate::math_utils::{logToLog10, maxElementIndex};
        use commons_math::{combinatorics::binomial_coefficient_log, special::log_gamma};
        if returnZeroIfRefIsMax && maxElementIndex(log10GenotypeLikelihoods)? == 0 {
            return Ok(0.0);
        }

        let ploidy = log10GenotypeLikelihoods.len() as i32 - 1;
        let log10_e = (self.math.log10)(std::f64::consts::E);
        let mut posteriors = Vec::with_capacity(log10GenotypeLikelihoods.len());
        for (index, &likelihood) in log10GenotypeLikelihoods.iter().enumerate() {
            let n = index as i32;
            let weight = binomial_coefficient_log(ploidy, n).map_err(error)?
                + log_gamma(f64::from(n) + self.snpPseudocount)
                + log_gamma(f64::from(ploidy - n) + self.refPseudocount);
            posteriors.push(likelihood + logToLog10(weight, log10_e));
        }
        if returnZeroIfRefIsMax && maxElementIndex(&posteriors)? == 0 {
            return Ok(0.0);
        }

        // normalizeFromLog10ToLinearSpace(...)[0] uses the entire ordered
        // sum, then only the reference posterior survives the conversion.
        let sum = self.math.log10SumLog10(&posteriors)?;
        let reference = posteriors.first().ok_or_else(|| indexError(0, 0))?;
        Ok(1.0 - (self.math.pow10)(reference - sum))
    }

    pub fn getPloidy(&self) -> i32 {
        self.defaultPloidy
    }

    pub fn calculate<'a>(&self, vc: &'a VariantContext) -> HtsResult<AFCalculationResult<'a>> {
        let genotypes = vc
            .getGenotypes()
            .getGenotypes()
            .map_err(|e| match e.getMessage() {
                Some(message) => error(format!("{}: {message}", e.className())),
                None => error(e.className()),
            })?;
        self.calculateMerged(
            vc.getContig(),
            vc.getStart(),
            vc.getAlleles(),
            genotypes.iter().map(|g| Sample::from(g.as_ref())),
            self.defaultPloidy,
        )
    }

    /// The caller supplies the validated alleles from the merged VariantContext,
    /// with a single REF first and distinct ALT alleles in their original order.
    pub fn calculateMerged<'a, 'g>(
        &self,
        contig: &str,
        pos: i32,
        alleles: &'a [Allele],
        samples: impl Iterator<Item = Sample<'g>> + Clone,
        defaultPloidy: i32,
    ) -> HtsResult<AFCalculationResult<'a>> {
        if !samples.clone().any(|g| g.pl.is_some()) {
            return Err(error(format!("java.lang.IllegalStateException: VariantContext  at {contig}:{pos}must contain at least one genotype with likelihoods -- did this VC exceed the max number of alt alleles?")));
        }
        let n = alleles.len();
        if n <= 1 {
            return Err(error(format!("java.lang.IllegalArgumentException: VariantContext  at {contig}:{pos}has only a single reference allele, but getLog10PNonRef requires at least alternate allele")));
        }
        // Only the fully represented diploid case has this fixed PL order.
        // Missing PLs, malformed vectors and mixed ploidy use normal validation.
        if n == 2
            && samples
                .clone()
                .all(|g| g.ploidy == 2 && g.pl.is_some_and(|pl| pl.len() == 3))
        {
            return self.calculateDiploidBiallelic(alleles, samples);
        }
        let mut enumerations: Vec<Enumeration> = Vec::new();
        let mut rows = Vec::with_capacity(samples.size_hint().0);
        for g in samples {
            if g.pl.is_none() && !(g.homRef && g.gq != -1 && g.ploidy == 2) {
                continue;
            }
            let i = match enumerations.iter().position(|e| e.ploidy == g.ploidy) {
                Some(i) => {
                    Enumeration::checkLength(g.pl, enumerations[i].states.len())?;
                    i
                }
                None => {
                    let count = Enumeration::genotypeCount(g.ploidy, n)?;
                    Enumeration::checkLength(g.pl, count)?;
                    enumerations.push(Enumeration::new(g.ploidy, count, self.math));
                    enumerations.len() - 1
                }
            };
            rows.push(Row {
                enumeration: i,
                fixed: enumerations[i].prepare(g, self.math)?,
            });
        }
        let prior: Vec<_> = alleles
            .iter()
            .map(|a| {
                if a.isReference() {
                    self.refPseudocount
                } else if a.length() == alleles[0].length() {
                    self.snpPseudocount
                } else {
                    self.indelPseudocount
                }
            })
            .collect();
        let mut frequencies = vec![-(self.math.log10)(n as f64); n];
        let mut counts = vec![0.0; n];
        let mut next = vec![0.0; n];
        let mut posteriors = Vec::new();
        let mut difference = f64::INFINITY;
        while difference > THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE {
            for e in &mut enumerations {
                e.update(&frequencies);
            }
            self.effectiveAlleleCounts(&rows, &enumerations, &mut next, &mut posteriors)?;
            difference = 0.0;
            for (old, new) in counts.iter().zip(&next) {
                let delta = (old - new).abs();
                if delta.is_nan() {
                    difference = delta;
                    break;
                }
                difference = difference.max(delta);
            }
            std::mem::swap(&mut counts, &mut next);
            for ((f, a), b) in frequencies.iter_mut().zip(&prior).zip(&counts) {
                *f = a + b;
            }
            crate::dirichlet::log10MeanWeights(&mut frequencies, self.math.log10)?;
        }
        // The last iteration updates the frequencies even on convergence.
        for e in &mut enumerations {
            e.update(&frequencies);
        }
        let mut zero = vec![0.0; n];
        let mut noVariant = 0.0;
        let span = alleles.iter().position(|a| *a == Allele::SPAN_DEL);
        let mut indices: Vec<Option<FinalIndices>> = std::iter::repeat_with(|| None)
            .take(enumerations.len())
            .collect();
        let mut values = Vec::new();
        for row in &rows {
            let e = &enumerations[row.enumeration];
            self.log10NormalizedGenotypePosteriors(row, e, &mut posteriors)?;
            if span.is_none() {
                noVariant += posteriors[0];
                if n == 2 {
                    continue;
                }
            }
            if e.ploidy == 0 && defaultPloidy != 0 {
                // The posterior uses the actual (zero) ploidy. Java only
                // substitutes the default when indexing this final vector.
                if let Some(del) = span {
                    let index = indexOfFirstGenotypeWithAllele(defaultPloidy, del as i32)
                        .map_err(error)? as usize;
                    if index >= posteriors.len() {
                        return Err(indexError(index, posteriors.len()));
                    }
                }
                let expected = Enumeration::genotypeCount(defaultPloidy, n)?;
                if expected > posteriors.len() {
                    return Err(indexError(posteriors.len(), posteriors.len()));
                }
            }
            let slot = &mut indices[row.enumeration];
            let sets = match slot {
                Some(sets) => sets,
                None => slot.insert(FinalIndices::new(e, n, span)?),
            };
            let mut probability = |subset: &[usize]| -> HtsResult<f64> {
                values.clear();
                values.extend(subset.iter().map(|&i| posteriors[i]));
                Ok(minimumZero(self.math.log10SumLog10(&values)?))
            };
            if span.is_some() {
                noVariant += probability(&sets.nonVariant)?;
            }
            for (total, subset) in zero.iter_mut().zip(&sets.absent) {
                *total += probability(subset)?;
            }
        }
        if n == 2 && span.is_none() {
            zero[1] = noVariant;
        }
        if !(noVariant <= 0.0) {
            return Err(error("java.lang.IllegalArgumentException: log10 posterior must be a valid log probability"));
        }
        Ok(AFCalculationResult {
            exp: self.math.exp,
            allelesUsedInGenotyping: alleles,
            alleleCountsOfMLE: integerAltAlleleCounts(&counts),
            log10PosteriorOfNoVariant: noVariant,
            log10pRefByAllele: zero[1..].to_vec(),
        })
    }

    /// Specialization of calculateMerged for PL order 00, 01, 11.
    /// Keep the sample order and both per-allele reductions unchanged.
    fn calculateDiploidBiallelic<'a, 'g>(
        &self,
        alleles: &'a [Allele],
        samples: impl Iterator<Item = Sample<'g>>,
    ) -> HtsResult<AFCalculationResult<'a>> {
        let math = self.math;
        let one = (math.factorialLog)(1);
        let combination =
            ((math.factorialLog)(2) - (one + one)) * (math.log10)(std::f64::consts::E);
        let logTwo = (math.log10)(2.0);
        let alt = if alleles[1].length() == alleles[0].length() {
            self.snpPseudocount
        } else {
            self.indelPseudocount
        };
        // GenotypeLikelihoods.fromPLs divides by -10.0. Addition of the
        // homozygote combination (positive zero) matters for signed zero.
        let rows: Vec<[f64; 3]> = samples
            .map(|g| {
                let pl =
                    g.pl.expect("diploid likelihoods checked before specialization");
                [
                    0.0 + f64::from(pl[0]) / -10.0,
                    combination + f64::from(pl[1]) / -10.0,
                    0.0 + f64::from(pl[2]) / -10.0,
                ]
            })
            .collect();
        let weights = |f: [f64; 2]| [0.0 + 2.0 * f[0], (0.0 + f[0]) + f[1], 0.0 + 2.0 * f[1]];
        let posterior = |row: &[f64; 3], w: &[f64; 3]| -> HtsResult<[f64; 3]> {
            let mut p = [row[0] + w[0], row[1] + w[1], row[2] + w[2]];
            math.normalizeLog10(&mut p)?;
            Ok(p)
        };
        let mut frequencies = [-logTwo; 2];
        let mut counts = [0.0; 2];
        loop {
            let w = weights(frequencies);
            let mut r = f64::NEG_INFINITY;
            let mut a = f64::NEG_INFINITY;
            for row in &rows {
                let p = posterior(row, &w)?;
                r = math.log10SumLog10Pair(r, p[0] + logTwo);
                r = math.log10SumLog10Pair(r, p[1] + 0.0);
                a = math.log10SumLog10Pair(a, p[1] + 0.0);
                a = math.log10SumLog10Pair(a, p[2] + logTwo);
            }
            let next = [(math.pow10)(r), (math.pow10)(a)];
            let dr = (counts[0] - next[0]).abs();
            let da = (counts[1] - next[1]).abs();
            counts = next;
            frequencies = [self.refPseudocount + counts[0], alt + counts[1]];
            crate::dirichlet::log10MeanWeights(&mut frequencies, math.log10)?;
            if dr.is_nan() || da.is_nan() || dr.max(da) <= THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE {
                break;
            }
        }
        let w = weights(frequencies);
        let span = alleles[1] == Allele::SPAN_DEL;
        let mut noVariant = 0.0;
        let mut absent = 0.0;
        for row in &rows {
            let p = posterior(row, &w)?;
            if span {
                // All three states contain only reference and spanning deletion.
                // Only 00 lacks the deletion itself.
                noVariant += minimumZero(math.log10SumLog10(&p)?);
                absent += minimumZero(p[0] + 0.0);
            } else {
                noVariant += p[0];
            }
        }
        if !(noVariant <= 0.0) {
            return Err(error("java.lang.IllegalArgumentException: log10 posterior must be a valid log probability"));
        }
        Ok(AFCalculationResult {
            exp: self.math.exp,
            allelesUsedInGenotyping: alleles,
            alleleCountsOfMLE: integerAltAlleleCounts(&counts),
            log10PosteriorOfNoVariant: noVariant,
            log10pRefByAllele: vec![if span { absent } else { noVariant }],
        })
    }

    fn log10NormalizedGenotypePosteriors(
        &self,
        row: &Row,
        e: &Enumeration,
        p: &mut Vec<f64>,
    ) -> HtsResult<()> {
        p.clear();
        p.extend(
            e.states
                .iter()
                .zip(&row.fixed)
                .map(|(s, fixed)| fixed + s.weighted),
        );
        self.math.normalizeLog10(p)
    }

    fn effectiveAlleleCounts(
        &self,
        rows: &[Row],
        enumerations: &[Enumeration],
        result: &mut [f64],
        p: &mut Vec<f64>,
    ) -> HtsResult<()> {
        result.fill(f64::NEG_INFINITY);
        for row in rows {
            let e = &enumerations[row.enumeration];
            self.log10NormalizedGenotypePosteriors(row, e, p)?;
            for (state, &prob) in e.states.iter().zip(p.iter()) {
                state.counts.forEachAlleleIndexAndCount(|a, c| {
                    let v = &mut result[a as usize];
                    *v = self
                        .math
                        .log10SumLog10Pair(*v, prob + e.logCopies[c as usize]);
                });
            }
        }
        for v in result {
            *v = (self.math.pow10)(*v);
        }
        Ok(())
    }
}
