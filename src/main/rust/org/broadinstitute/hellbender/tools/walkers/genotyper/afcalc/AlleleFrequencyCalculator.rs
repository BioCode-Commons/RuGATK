//! Germline frequency inference for the VariantContext overloads in GATK 4.7.
#![allow(non_snake_case)]
use crate::{
    af_calculation_result::AFCalculationResult,
    allele_frequency_calculator_native::{integerAltAlleleCounts, minimumZero},
    dirichlet::Dirichlet,
    genotype_allele_counts::GenotypeAlleleCounts,
    genotype_index_calculator::in_process::{alleleCountsToIndex, genotypeCount},
    genotype_utils::{approximateDiploidLikelihoods, genotypeIsUsableForAFCalculation},
    instance_method::invoke,
    math_utils::{normalizeLog10, pow10, AlleleFrequencyLog10Methods},
    natural_log_utils::unary,
    reference_types::HtsResult,
};
use jni::{
    errors::Error,
    objects::{JDoubleArray, JObject, JString},
    JNIEnv,
};
use std::collections::HashMap;
const THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE: f64 = 0.1;
const HOM_REF_GENOTYPE_INDEX: usize = 0;

pub struct AlleleFrequencyCalculator {
    refPseudocount: f64,
    snpPseudocount: f64,
    indelPseudocount: f64,
    defaultPloidy: i32,
}

fn invalid<T>(env: &mut JNIEnv, argument: bool, message: &str) -> HtsResult<T> {
    env.throw_new(
        if argument {
            "java/lang/IllegalArgumentException"
        } else {
            "java/lang/IllegalStateException"
        },
        message,
    )?;
    Err(Error::JavaException.into())
}

fn values(env: &mut JNIEnv, array: JObject) -> HtsResult<Vec<f64>> {
    let a = env.auto_local(JDoubleArray::from(array));
    let mut result = vec![0.0; env.get_array_length(&*a)? as usize];
    env.get_double_array_region(&*a, 0, &mut result)?;
    Ok(result)
}

// MathArrays checks both lengths before reading either input. Keep the
// Commons Math exception object, including its localized message and dimensions.
#[cold]
fn dimensionMismatch<T>(
    env: &mut JNIEnv,
    method: &'static str,
    line: i32,
    first: usize,
    second: usize,
) -> HtsResult<T> {
    let exception = env.new_object(
        "org/apache/commons/math3/exception/DimensionMismatchException",
        "(II)V",
        &[(first as i32).into(), (second as i32).into()],
    )?;
    crate::java_stack_trace::Site::new(
        "org.apache.commons.math3.util.MathArrays", method, "MathArrays.java", line,
    ).attach(env, &exception)?;
    env.throw(jni::objects::JThrowable::from(exception))?;
    Err(Error::JavaException.into())
}

fn string(env: &mut JNIEnv, x: &JObject) -> HtsResult<String> {
    let raw = invoke!(env, x, "toString", "()Ljava/lang/String;", &[])?.l()?;
    let value = env.auto_local(JString::from(raw));
    let text: String = env.get_string(&value)?.into();
    Ok(text)
}
fn loc(env: &mut JNIEnv, vc: &JObject) -> HtsResult<String> {
    let x = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
    let contig = env.auto_local(JString::from(x));
    let text: String = env.get_string(&contig)?.into();
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    Ok(format!("VariantContext  at {text}:{start}"))
}

fn genotypeIndicesWithOnlyRefAndSpanDel(
    env: &mut JNIEnv,
    ploidy: i32,
    alleles: &JObject,
    span: &JObject,
) -> HtsResult<Vec<usize>> {
    if !invoke!(
        env,
        alleles,
        "contains",
        "(Ljava/lang/Object;)Z",
        &[span.into()]
    )?
    .z()?
    {
        return Ok(vec![HOM_REF_GENOTYPE_INDEX]);
    }
    let index = invoke!(
        env,
        alleles,
        "indexOf",
        "(Ljava/lang/Object;)I",
        &[span.into()]
    )?
    .i()?;
    (0..=ploidy)
        .map(|n| {
            Ok(
                alleleCountsToIndex(env, ploidy, [(0, ploidy - n), (index, n)].into_iter())?
                    as usize,
            )
        })
        .collect()
}

// Scalar constants are local to one VariantContext. The allele frequencies
// change on every iteration, even when genotype likelihoods are fixed.
#[derive(Default)]
struct SiteConstants<'j> {
    math: AlleleFrequencyLog10Methods<'j>,
    diploid_count: Option<i32>,
    log10_e: Option<f64>,
    log10_copies: [Option<f64>; 2],
    diploid_combinations: [Option<f64>; 2],
}

impl SiteConstants<'_> {
    fn count(&mut self, env: &mut JNIEnv, ploidy: i32, allele_count: i32) -> HtsResult<i32> {
        if ploidy != 2 {
            return Ok(genotypeCount(env, ploidy, allele_count)?);
        }
        if let Some(value) = self.diploid_count {
            return Ok(value);
        }
        let value = genotypeCount(env, ploidy, allele_count)?;
        self.diploid_count = Some(value);
        Ok(value)
    }
    fn log10_e(&mut self, env: &mut JNIEnv) -> HtsResult<f64> {
        if let Some(value) = self.log10_e {
            return Ok(value);
        }
        let value = self.math.log10(env, std::f64::consts::E)?;
        self.log10_e = Some(value);
        Ok(value)
    }
    fn combination(
        &mut self,
        env: &mut JNIEnv,
        gac: &GenotypeAlleleCounts,
        log10_e: f64,
    ) -> HtsResult<f64> {
        if gac.ploidy() != 2 {
            return Ok(gac.log10CombinationCountInProcess(env, log10_e)?);
        }
        // The ordered copy counts for diploids are exactly [2] or [1, 1].
        // The original factorial sum never reads the allele indices.
        let slot = &mut self.diploid_combinations[gac.distinct_allele_count() - 1];
        if let Some(value) = *slot {
            return Ok(value);
        }
        let value = gac.log10CombinationCountInProcess(env, log10_e)?;
        *slot = Some(value);
        Ok(value)
    }
    fn log10_count(&mut self, env: &mut JNIEnv, count: u32) -> HtsResult<f64> {
        if !(1..=2).contains(&count) {
            return Ok(self.math.log10(env, f64::from(count))?);
        }
        let slot = &mut self.log10_copies[count as usize - 1];
        if let Some(value) = *slot {
            return Ok(value);
        }
        let value = self.math.log10(env, f64::from(count))?;
        *slot = Some(value);
        Ok(value)
    }
}

fn log10NormalizedGenotypePosteriors(
    env: &mut JNIEnv,
    g: &JObject,
    frequencies: &[f64],
    site: &mut SiteConstants<'_>,
    prepared: &mut Option<Vec<[f64; 3]>>,
) -> HtsResult<Vec<f64>> {
    let alleleCount = frequencies.len() as i32;
    let likelihoods = if invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()? {
        invoke!(
            env,
            g,
            "getLikelihoods",
            "()Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
            &[]
        )?
        .l()?
    } else if invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
        || invoke!(env, g, "isNoCall", "()Z", &[])?.z()?
    {
        if invoke!(env, g, "getPloidy", "()I", &[])?.i()? != 2 {
            let name = string(env, g)?;
            return invalid(env,false,&format!("Likelihoods are required to calculate posteriors for hom-refs with ploidy != 2, but were not found for genotype {name}"));
        }
        if !invoke!(env, g, "hasGQ", "()Z", &[])?.z()? {
            let name = string(env, g)?;
            return invalid(
                env,
                false,
                &format!("Genotype {name} does not contain GQ necessary to calculate posteriors."),
            );
        }
        let len = site.count(env, 2, alleleCount)?;
        approximateDiploidLikelihoods(env, g, len)?
    } else {
        let name = string(env, g)?;
        return invalid(
            env,
            false,
            &format!(
                "Genotype {name} does not contain likelihoods necessary to calculate posteriors."
            ),
        );
    };
    let likelihoods = env.auto_local(likelihoods);
    let vector = invoke!(env, &likelihoods, "getAsVector", "()[D", &[])?.l()?;
    let log10Likelihoods = values(env, vector)?;
    let ploidy = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
    let n = site.count(env, ploidy, alleleCount)? as usize;
    if n != log10Likelihoods.len() {
        return invalid(
            env,
            false,
            "Ploidy, allele count, and genotype likelihoods are inconsistent",
        );
    }
    let mut posteriors = Vec::with_capacity(n);
    let mut terms = [0.0; 3];
    if ploidy != 2 || n != 3 {
        *prepared = None;
    }
    let mut gac = GenotypeAlleleCounts::first(ploidy as u32);
    let log10_e = site.log10_e(env)?;
    for (i, like) in log10Likelihoods.into_iter().enumerate() {
        if i > 0 {
            gac.increase();
        }
        let combination = site.combination(env, &gac, log10_e)?;
        let weighted = gac.sum_over_allele_indices_and_counts(|index, count| {
            f64::from(count) * frequencies[index as usize]
        });
        let fixed = combination + like;
        if prepared.is_some() {
            terms[i] = fixed;
        }
        posteriors.push(fixed + weighted);
    }
    site.math.normalizeLog10(env, &mut posteriors)?;
    if let Some(rows) = prepared {
        rows.push(terms);
    }
    Ok(posteriors)
}

// For a private diploid biallelic site, the likelihood plus multinomial
// coefficient is sample-specific and fixed. The three frequency weights
// are shared by all samples for just one iteration. Preserve the original
// genotype order, IndexRange's initial +0.0, and every normalization.
fn diploidPosteriors(
    env: &mut JNIEnv,
    rows: &[[f64; 3]],
    frequencies: &[f64],
    math: &AlleleFrequencyLog10Methods,
    mut consume: impl FnMut(&mut JNIEnv, [f64; 3]) -> HtsResult<()>,
) -> HtsResult<()> {
    let weights = [
        0.0 + 2.0 * frequencies[0],
        (0.0 + frequencies[0]) + frequencies[1],
        0.0 + 2.0 * frequencies[1],
    ];
    for row in rows {
        let mut p = [row[0] + weights[0], row[1] + weights[1], row[2] + weights[2]];
        math.normalizeLog10(env, &mut p)?;
        consume(env, p)?;
    }
    Ok(())
}

fn effectiveAlleleCounts(
    env: &mut JNIEnv,
    genotypes: &JObject,
    frequencies: &[f64],
    site: &mut SiteConstants<'_>,
    prepared: &mut Option<Vec<[f64; 3]>>,
) -> HtsResult<Vec<f64>> {
    let mut result = vec![f64::NEG_INFINITY; frequencies.len()];
    if let Some(rows) = prepared.as_ref().filter(|rows| !rows.is_empty()) {
        let one = site.log10_count(env, 1)?;
        let two = site.log10_count(env, 2)?;
        let math = &site.math;
        diploidPosteriors(env, rows, frequencies, math, |env, p| {
            result[0] = math.log10SumLog10Pair(env, result[0], p[0] + two)?;
            result[0] = math.log10SumLog10Pair(env, result[0], p[1] + one)?;
            result[1] = math.log10SumLog10Pair(env, result[1], p[1] + one)?;
            result[1] = math.log10SumLog10Pair(env, result[1], p[2] + two)?;
            Ok(())
        })?;
        for value in &mut result {
            *value = math.pow10(env, *value)?;
        }
        return Ok(result);
    }
    let fast = if prepared.is_some() {
        let class = env.find_class("htsjdk/variant/variantcontext/FastGenotype")?;
        Some(env.auto_local(class))
    } else { None };
    crate::genotyping_engine::forEach(env, genotypes, |env, g| {
        if let Some(class) = &fast {
            if g.is_null() || !env.is_instance_of(g, &**class)? {
                *prepared = None;
            }
        }
        if !genotypeIsUsableForAFCalculation(env, g)? {
            return Ok(());
        }
        let posteriors = log10NormalizedGenotypePosteriors(env, g, frequencies, site, prepared)?;
        let ploidy = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
        let mut gac = GenotypeAlleleCounts::first(ploidy as u32);
        for (i, p) in posteriors.into_iter().enumerate() {
            if i > 0 {
                gac.increase();
            }
            for &(a, count) in gac.allele_counts() {
                let value = p + site.log10_count(env, count)?;
                let current = &mut result[a as usize];
                *current = site.math.log10SumLog10Pair(env, *current, value)?;
            }
        }
        Ok(())
    })?;
    for v in &mut result {
        *v = site.math.pow10(env, *v)?;
    }
    Ok(result)
}

impl AlleleFrequencyCalculator {
    pub fn new(
        refPseudocount: f64,
        snpPseudocount: f64,
        indelPseudocount: f64,
        defaultPloidy: i32,
    ) -> Self {
        Self {
            refPseudocount,
            snpPseudocount,
            indelPseudocount,
            defaultPloidy,
        }
    }
    pub fn getPloidy(&self) -> i32 {
        self.defaultPloidy
    }
    pub fn makeCalculator(
        env: &mut JNIEnv,
        snpHeterozygosity: f64,
        heterozygosityStandardDeviation: f64,
        indelHeterozygosity: f64,
        samplePloidy: i32,
    ) -> HtsResult<Self> {
        let variance = env
            .call_static_method(
                "java/lang/Math",
                "pow",
                "(DD)D",
                &[heterozygosityStandardDeviation.into(), 2.0_f64.into()],
            )?
            .d()?;
        let refPseudocount = snpHeterozygosity / variance;
        Ok(Self::new(
            refPseudocount,
            snpHeterozygosity * refPseudocount,
            indelHeterozygosity * refPseudocount,
            samplePloidy,
        ))
    }

    pub fn calculate<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        defaultPloidy: i32,
    ) -> HtsResult<AFCalculationResult<'j>> {
        self.calculateImpl(env, vc, defaultPloidy, false)
    }

    pub(crate) fn calculateImpl<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        defaultPloidy: i32,
        privateMerged: bool,
    ) -> HtsResult<AFCalculationResult<'j>> {
        if vc.is_null() {
            return invalid(env, true, "VariantContext cannot be null");
        }
        let gs = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        if !crate::genotyping_engine::anyGenotype(env, &gs, |env, x| {
            Ok(invoke!(env, x, "hasLikelihoods", "()Z", &[])?.z()?)
        })? {
            let where_ = loc(env, vc)?;
            return invalid(env,false,&format!("{where_}must contain at least one genotype with likelihoods -- did this VC exceed the max number of alt alleles?"));
        }
        let n = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()? as usize;
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        if n <= 1 {
            let where_ = loc(env, vc)?;
            return invalid(env,true,&format!("{where_}has only a single reference allele, but getLog10PNonRef requires at least alternate allele"));
        }
        let genotypes = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let refLength = invoke!(env, &reference, "length", "()I", &[])?.i()?;
        let mut prior = Vec::with_capacity(n);
        crate::genotyping_engine::forEach(env, &alleles, |env, a| {
            prior.push(if invoke!(env, a, "isReference", "()Z", &[])?.z()? {
                self.refPseudocount
            } else if invoke!(env, a, "length", "()I", &[])?.i()? == refLength {
                self.snpPseudocount
            } else {
                self.indelPseudocount
            });
            Ok(())
        })?;
        let mut alleleCounts = vec![0.; n];
        let mut site = SiteConstants {
            math: AlleleFrequencyLog10Methods::bind(env)?,
            ..SiteConstants::default()
        };
        let mut frequencies = vec![-site.math.log10(env, n as f64)?; n];
        let mut prepared = (privateMerged && n == 2).then(Vec::new);
        let mut difference = f64::INFINITY;
        while difference > THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE {
            let newCounts = effectiveAlleleCounts(env, &genotypes, &frequencies, &mut site, &mut prepared)?;
            // effectiveAlleleCounts returns one count per frequency. The old
            // frequencies are no longer read, so reuse their buffer for both
            // MathArrays results without modifying the prior or either count.
            if alleleCounts.len() != newCounts.len() {
                return dimensionMismatch(env, "ebeSubtract", 147, alleleCounts.len(), newCounts.len());
            }
            for ((delta, &old), &new) in frequencies.iter_mut().zip(&alleleCounts).zip(&newCounts) {
                *delta = old - new;
            }
            difference = 0.0;
            for &delta in &frequencies {
                // DoubleStream.max propagates NaN.
                let magnitude = delta.abs();
                if magnitude.is_nan() {
                    difference = magnitude;
                    break;
                }
                difference = difference.max(magnitude);
            }
            alleleCounts = newCounts;
            // The prior comes from getAlleles(), independently of getNAlleles().
            if prior.len() != alleleCounts.len() {
                return dimensionMismatch(env, "ebeAdd", 125, prior.len(), alleleCounts.len());
            }
            for ((posterior, &a), &b) in frequencies.iter_mut().zip(&prior).zip(&alleleCounts) {
                *posterior = a + b;
            }
            // The posterior is private to this iteration. Only its transformed
            // weights are needed on the next pass or in finish().
            Dirichlet::log10MeanWeightsInPlace(env, &mut frequencies)?;
        }
        Self::finish(
            &mut site,
            env,
            &alleles,
            &genotypes,
            defaultPloidy,
            &frequencies,
            &alleleCounts,
            prepared.as_deref(),
        )
    }

    fn finish<'j>(
        site: &mut SiteConstants<'_>,
        env: &mut JNIEnv<'j>,
        alleles: &JObject,
        genotypes: &JObject,
        defaultPloidy: i32,
        frequencies: &[f64],
        alleleCounts: &[f64],
        prepared: Option<&[[f64; 3]]>,
    ) -> HtsResult<AFCalculationResult<'j>> {
        let n = alleleCounts.len();
        let mut zero = vec![0.0; n];
        let mut noVariant = 0.0;
        let span = env
            .get_static_field(
                "htsjdk/variant/variantcontext/Allele",
                "SPAN_DEL",
                "Lhtsjdk/variant/variantcontext/Allele;",
            )?
            .l()?;
        let spanning = invoke!(
            env,
            alleles,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[(&span).into()]
        )?
        .z()?;
        if let Some(rows) = prepared.filter(|_| !spanning) {
            diploidPosteriors(env, rows, frequencies, &site.math, |_, p| {
                noVariant += p[HOM_REF_GENOTYPE_INDEX];
                Ok(())
            })?;
        } else {
            let mut indices = HashMap::new();
            let mut absent = vec![Vec::new(); n];
            crate::genotyping_engine::forEach(env, genotypes, |env, g| {
                if !genotypeIsUsableForAFCalculation(env, g)? {
                    return Ok(());
                }
                let p = invoke!(env, g, "getPloidy", "()I", &[])?.i()?;
                let ploidy = if p == 0 { defaultPloidy } else { p };
                let posteriors = log10NormalizedGenotypePosteriors(env, g, frequencies, site, &mut None)?;
                if !spanning {
                    noVariant += posteriors[HOM_REF_GENOTYPE_INDEX];
                } else {
                    if let std::collections::hash_map::Entry::Vacant(entry) = indices.entry(ploidy) {
                        entry.insert(genotypeIndicesWithOnlyRefAndSpanDel(
                            env, ploidy, alleles, &span,
                        )?);
                    }
                    let mut entries = Vec::with_capacity(indices[&ploidy].len());
                    for &idx in &indices[&ploidy] {
                        let Some(p) = posteriors.get(idx) else {
                            env.throw_new(
                                "java/lang/ArrayIndexOutOfBoundsException",
                                format!("Index {idx} out of bounds for length {}", posteriors.len()),
                            )?;
                            return Err(Error::JavaException.into());
                        };
                        entries.push(*p);
                    }
                    let sum = site.math.log10SumLog10(env, &entries)?;
                    noVariant += minimumZero(sum);
                }
                if n == 2 && !spanning {
                    return Ok(());
                }
                absent.iter_mut().for_each(Vec::clear);
                let mut gac = GenotypeAlleleCounts::first(ploidy as u32);
                let count = site.count(env, ploidy, n as i32)? as usize;
                for i in 0..count {
                    if i != 0 {
                        gac.increase();
                    }
                    let Some(p) = posteriors.get(i) else {
                        env.throw_new(
                            "java/lang/ArrayIndexOutOfBoundsException",
                            format!("Index {i} out of bounds for length {}", posteriors.len()),
                        )?;
                        return Err(Error::JavaException.into());
                    };
                    gac.for_each_absent_allele_index(n as u32, |a| absent[a as usize].push(*p))?;
                }
                for (total, values) in zero.iter_mut().zip(&absent) {
                    let sum = site.math.log10SumLog10(env, values)?;
                    *total += minimumZero(sum);
                }
                Ok(())
            })?;
        }
        if n == 2 && !spanning {
            zero[1] = noVariant;
        }
        let counts = integerAltAlleleCounts(alleleCounts);
        let probabilities = env.new_object("java/util/HashMap", "()V", &[])?;
        for (a, &value) in zero.iter().enumerate().skip(1) {
            let allele = invoke!(
                env,
                alleles,
                "get",
                "(I)Ljava/lang/Object;",
                &[(a as i32).into()]
            )?
            .l()?;
            let allele = env.auto_local(allele);
            let prob = env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[value.into()],
                )?
                .l()?;
            let prob = env.auto_local(prob);
            invoke!(
                env,
                &probabilities,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&*allele).into(), (&*prob).into()]
            )?;
        }
        Ok(AFCalculationResult::new(
            env,
            Some(counts.as_slice()),
            alleles,
            noVariant,
            &probabilities,
        )?)
    }
}

pub use crate::cluster_math::ClusterMath;

impl AlleleFrequencyCalculator {
    /// Exact biallelic marginalization used by the single-sample active genotyper.
    pub fn calculateSingleSampleBiallelicNonRefPosterior(
        &self,
        math: &mut ClusterMath,
        log10GenotypeLikelihoods: &[f64],
        returnZeroIfRefIsMax: bool,
    ) -> HtsResult<f64> {
        use crate::math_utils::{logToLog10, maxElementIndex};
        #[cfg(target_arch = "x86_64")]
        {
            use crate::{
                allele_frequency_calculator_native::AlleleFrequencyCalculator as Native,
                math_utils_native::Log10Math,
            };
            let native = Native::new(
                self.refPseudocount,
                self.snpPseudocount,
                self.indelPseudocount,
                self.defaultPloidy,
                Log10Math {
                    exp: rupicard_jdk::java::lang::math::exp_f64,
                    log10: crate::math_utils::jdkLog10,
                    factorialLog: commons_math::combinatorics::factorial_log,
                    pow10: rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10,
                },
            );
            // An invalid vector can require a pending Java exception. Preserve
            // the original diagnostic path when the native reduction fails.
            if let Ok(result) = native.calculateSingleSampleBiallelicNonRefPosterior(
                log10GenotypeLikelihoods,
                returnZeroIfRefIsMax,
            ) {
                return Ok(result);
            }
        }
        if returnZeroIfRefIsMax && maxElementIndex(log10GenotypeLikelihoods)? == 0 {
            return Ok(0.0);
        }
        let ploidy = log10GenotypeLikelihoods.len() as i32 - 1;
        let log10_e = unary(math.env(), "log10", std::f64::consts::E)?;
        let mut posteriors = Vec::with_capacity(log10GenotypeLikelihoods.len());
        for (index, &likelihood) in log10GenotypeLikelihoods.iter().enumerate() {
            let n = index as i32;
            let weight = math.log_choose(ploidy, n)?
                + math.log_gamma(f64::from(n) + self.snpPseudocount)?
                + math.log_gamma(f64::from(ploidy - n) + self.refPseudocount)?;
            posteriors.push(likelihood + logToLog10(weight, log10_e));
        }
        if returnZeroIfRefIsMax && maxElementIndex(&posteriors)? == 0 {
            return Ok(0.0);
        }
        normalizeLog10(math.env(), &mut posteriors)?;
        let reference = posteriors.first().ok_or_else(|| crate::reference_types::Failure(
            3, "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        ))?;
        Ok(1.0 - pow10(math.env(), *reference)?)
    }
}
