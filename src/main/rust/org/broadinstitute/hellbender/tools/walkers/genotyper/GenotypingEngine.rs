//! Allele selection, deletion tracking, thresholds and genotyping annotations.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::NUMBER_OF_DISCOVERED_ALLELES_KEY,
    gatk_vcf_header_lines::GATKVCFHeaderLines, reference_types::HtsResult,
};
use jni::{objects::JObject, JNIEnv};

pub fn getAppropriateVCFInfoHeaders<'j>(
    env: &mut JNIEnv<'j>,
    registry: &mut GATKVCFHeaderLines,
    annotateNumberOfAllelesDiscovered: bool,
) -> HtsResult<JObject<'j>> {
    let headerInfo = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
    if annotateNumberOfAllelesDiscovered {
        let line = registry.getInfoLine(env, NUMBER_OF_DISCOVERED_ALLELES_KEY, false)?;
        env.call_method(
            &headerInfo,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&line).into()],
        )?;
    }
    Ok(headerInfo)
}

use crate::{
    af_calculation_result::AFCalculationResult,
    annotation_values::put,
    gatk_vcf_constants::{AS_QUAL_KEY, MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY},
    instance_method::invoke,
};

/// Settings used when composing the call. The normal and force-output
/// engines have distinct configurations.
pub struct CallAttributes {
    pub doAlleleSpecificCalcs: bool,
    pub annotateNumberOfAllelesDiscovered: bool,
}

pub(crate) fn forEach(
    env: &mut JNIEnv,
    items: &JObject,
    mut visit: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<()>,
) -> HtsResult<()> {
    let iter = invoke!(env, items, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let iter = env.auto_local(iter);
    while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
        let item = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let item = env.auto_local(item);
        visit(env, &item)?;
    }
    Ok(())
}

fn integer<'j>(env: &mut JNIEnv<'j>, value: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[value.into()],
        )?
        .l()?)
}

fn calculateMLEAlleleFrequencies<'j>(
    env: &mut JNIEnv<'j>,
    alleleCountsofMLE: &JObject,
    genotypes: &JObject,
) -> HtsResult<JObject<'j>> {
    // AN counts each called allele, including called alleles of a partial genotype.
    let mut AN = 0_i64;
    forEach(env, genotypes, |env, g| {
        let alleles = invoke!(env, g, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let alleles = env.auto_local(alleles);
        forEach(env, &alleles, |env, a| {
            if invoke!(env, a, "isCalled", "()Z", &[])?.z()? {
                AN = AN.wrapping_add(1);
            }
            Ok(())
        })
    })?;
    let frequencies = env.new_object("java/util/ArrayList", "()V", &[])?;
    forEach(env, alleleCountsofMLE, |env, ac| {
        let count = invoke!(env, ac, "intValue", "()I", &[])?.i()?;
        // The original Math.min propagates NaN, including when AN and AC are both zero.
        let raw = f64::from(count) / (AN as f64);
        let freq = env
            .call_static_method(
                "java/lang/Math",
                "min",
                "(DD)D",
                &[1.0f64.into(), raw.into()],
            )?
            .d()?;
        let value = env
            .call_static_method(
                "java/lang/Double",
                "valueOf",
                "(D)Ljava/lang/Double;",
                &[freq.into()],
            )?
            .l()?;
        let value = env.auto_local(value);
        invoke!(
            env,
            &frequencies,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&*value).into()]
        )?;
        Ok(())
    })?;
    Ok(frequencies)
}

fn alleleQual(env: &mut JNIEnv, p: f64) -> HtsResult<i32> {
    Ok(env
        .call_static_method("java/lang/Math", "round", "(D)J", &[(p * -10.0).into()])?
        .j()? as i32)
}

impl CallAttributes {
    pub fn composeCallAttributes<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        alleleCountsofMLE: &JObject,
        AFresult: &AFCalculationResult,
        allAllelesToUse: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let attributes = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
        if !invoke!(env, alleleCountsofMLE, "isEmpty", "()Z", &[])?.z()? {
            put(env, &attributes, MLE_ALLELE_COUNT_KEY, alleleCountsofMLE)?;
            let MLEfrequencies = calculateMLEAlleleFrequencies(env, alleleCountsofMLE, genotypes)?;
            put(env, &attributes, MLE_ALLELE_FREQUENCY_KEY, &MLEfrequencies)?;
        }
        if self.doAlleleSpecificCalcs {
            let mut perAlleleQuals = Vec::new();
            if invoke!(
                env,
                AFresult.getAllelesUsedInGenotyping(),
                "size",
                "()I",
                &[]
            )?
            .i()?
                > 2
            {
                forEach(env, allAllelesToUse, |env, a| {
                    if invoke!(env, a, "isNonReference", "()Z", &[])?.z()? {
                        let p = AFresult.getLog10PosteriorOfAlleleAbsent(env, a)?;
                        perAlleleQuals.push(alleleQual(env, p)?);
                    }
                    Ok(())
                })?;
            } else {
                perAlleleQuals.push(alleleQual(env, AFresult.log10ProbOnlyRefAlleleExists())?);
            }
            let values = env.new_object("java/util/ArrayList", "()V", &[])?;
            for q in perAlleleQuals {
                // The second Math.round takes a float after unboxing Integer.
                let rounded = env
                    .call_static_method("java/lang/Math", "round", "(F)I", &[(q as f32).into()])?
                    .i()?;
                let boxed = integer(env, rounded)?;
                let boxed = env.auto_local(boxed);
                invoke!(
                    env,
                    &values,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*boxed).into()]
                )?;
            }
            put(env, &attributes, AS_QUAL_KEY, &values)?;
        }
        if self.annotateNumberOfAllelesDiscovered {
            let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
            let n = invoke!(env, &alts, "size", "()I", &[])?.i()?;
            let n = integer(env, n)?;
            put(env, &attributes, NUMBER_OF_DISCOVERED_ALLELES_KEY, &n)?;
        }
        Ok(attributes)
    }
}

use crate::{
    gatk_vcf_constants::SpanningDeletionAlleles, output_mode::OutputMode,
    simple_interval::SimpleInterval,
};
use jni::objects::JString;
use std::{cmp::Ordering, collections::BinaryHeap};

pub trait GenotypingPolicy {
    fn forceKeepAllele(&self, allele: &JObject) -> bool;
    fn callSourceString(&self) -> &'static str;
    fn annotateAllSitesWithPLs(&self) -> bool {
        false
    }
    /// Policies that need HTSJDK allele comparisons can use the current JNI frame.
    fn forceKeepAlleleWithEnv(&self, _env: &mut JNIEnv, allele: &JObject) -> HtsResult<bool> {
        Ok(self.forceKeepAllele(allele))
    }
}

pub struct OutputAlleleSubset<'j> {
    pub alleles: JObject<'j>,
    pub siteIsMonomorphic: bool,
    mleCounts: JObject<'j>,
}
impl<'j> OutputAlleleSubset<'j> {
    pub fn outputAlleles<'e>(
        &self,
        env: &mut JNIEnv<'e>,
        referenceAllele: &JObject,
    ) -> HtsResult<JObject<'e>> {
        let result = env.new_object("java/util/ArrayList", "()V", &[])?;
        invoke!(
            env,
            &result,
            "add",
            "(Ljava/lang/Object;)Z",
            &[referenceAllele.into()]
        )?;
        invoke!(
            env,
            &result,
            "addAll",
            "(Ljava/util/Collection;)Z",
            &[(&self.alleles).into()]
        )?;
        Ok(result)
    }
    pub fn alternativeAlleleMLECounts(&self) -> &JObject<'j> {
        &self.mleCounts
    }
}

// Java PriorityQueue orders upstream deletions by increasing end only.
struct Deletion(SimpleInterval);
impl PartialEq for Deletion {
    fn eq(&self, other: &Self) -> bool {
        self.0.getEnd() == other.0.getEnd()
    }
}
impl Eq for Deletion {}
impl Ord for Deletion {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.getEnd().cmp(&self.0.getEnd())
    }
}
impl PartialOrd for Deletion {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

pub struct GenotypingEngine<P> {
    pub policy: P,
    pub outputMode: OutputMode,
    pub standardConfidenceForCalling: f64,
    upstreamDeletionsLoc: BinaryHeap<Deletion>,
}

fn vcContig(env: &mut JNIEnv, vc: &JObject) -> HtsResult<String> {
    let x = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
    let s = env.auto_local(JString::from(x));
    let name: String = env.get_string(&s)?.into();
    Ok(name)
}
fn nonRef<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "NON_REF_ALLELE",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?)
}
pub fn noAllelesOrFirstAlleleIsNotNonRef(
    env: &mut JNIEnv,
    altAlleles: &JObject,
) -> HtsResult<bool> {
    crate::annotation_values::require_variant(env, altAlleles)?;
    if invoke!(env, altAlleles, "isEmpty", "()Z", &[])?.z()? {
        return Ok(true);
    }
    let first = invoke!(env, altAlleles, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
    let first = env.auto_local(first);
    let nr = nonRef(env)?;
    let nr = env.auto_local(nr);
    // Java uses reference inequality here, not Allele.equals.
    Ok(!env.is_same_object(&first, &nr)?)
}
impl<P: GenotypingPolicy> GenotypingEngine<P> {
    pub fn new(policy: P, outputMode: OutputMode, standardConfidenceForCalling: f64) -> Self {
        Self {
            policy,
            outputMode,
            standardConfidenceForCalling,
            upstreamDeletionsLoc: BinaryHeap::new(),
        }
    }
    pub fn emitAllActiveSites(&self) -> bool {
        self.outputMode == OutputMode::EMIT_ALL_ACTIVE_SITES
    }
    pub fn passesEmitThreshold(&self, conf: f64, bestGuessIsRef: bool) -> bool {
        (self.outputMode == OutputMode::EMIT_ALL_CONFIDENT_SITES || !bestGuessIsRef)
            && self.passesCallThreshold(conf)
    }
    pub fn passesCallThreshold(&self, conf: f64) -> bool {
        conf >= self.standardConfidenceForCalling
    }
    pub fn clearUpstreamDeletionsLoc(&mut self) {
        self.upstreamDeletionsLoc.clear();
    }
    pub fn isVcCoveredByDeletion(&self, env: &mut JNIEnv, vc: &JObject) -> HtsResult<bool> {
        if self.upstreamDeletionsLoc.is_empty() {
            return Ok(false);
        }
        let contig = vcContig(env, vc)?;
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        Ok(self.upstreamDeletionsLoc.iter().any(|Deletion(loc)| {
            loc.getContig() == contig && loc.getStart() < start && start <= loc.getEnd()
        }))
    }
    pub fn recordDeletions(
        &mut self,
        env: &mut JNIEnv,
        vc: &JObject,
        emittedAlleles: &JObject,
    ) -> HtsResult<()> {
        while let Some(Deletion(top)) = self.upstreamDeletionsLoc.peek() {
            if top.getContig() != vcContig(env, vc)?
                || top.getEnd() < invoke!(env, vc, "getStart", "()I", &[])?.i()?
            {
                self.upstreamDeletionsLoc.pop();
            } else {
                break;
            }
        }
        forEach(env, emittedAlleles, |env, allele| {
            let reference = invoke!(
                env,
                vc,
                "getReference",
                "()Lhtsjdk/variant/variantcontext/Allele;",
                &[]
            )?
            .l()?;
            let reference = env.auto_local(reference);
            let deletionSize = invoke!(env, &reference, "length", "()I", &[])?
                .i()?
                .wrapping_sub(invoke!(env, allele, "length", "()I", &[])?.i()?);
            if deletionSize > 0 {
                let contig = vcContig(env, vc)?;
                let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
                let loc = match SimpleInterval::new(
                    Some(&contig),
                    start,
                    start.wrapping_add(deletionSize),
                ) {
                    Ok(v) => v,
                    Err(ex) => {
                        env.throw_new(ex.class.replace('.', "/"), ex.message)?;
                        return Err(jni::errors::Error::JavaException.into());
                    }
                };
                self.upstreamDeletionsLoc.push(Deletion(loc));
            }
            Ok(())
        })
    }

    pub fn calculateOutputAlleleSubset<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        afCalculationResult: &AFCalculationResult,
        vc: &JObject,
        forcedAlleles: &JObject,
        spanning: &SpanningDeletionAlleles,
    ) -> HtsResult<OutputAlleleSubset<'j>> {
        let outputAlleles = env.new_object("java/util/ArrayList", "()V", &[])?;
        let mleCounts = env.new_object("java/util/ArrayList", "()V", &[])?;
        let mut siteIsMonomorphic = true;
        let alleles = afCalculationResult.getAllelesUsedInGenotyping();
        let alternativeAlleleCount = invoke!(env, alleles, "size", "()I", &[])?.i()? - 1;
        forEach(env, alleles, |env, allele| {
            if invoke!(env, allele, "isReference", "()Z", &[])?.z()? {
                // The original reads the reference length even though it is not used later.
                invoke!(env, allele, "length", "()I", &[])?.i()?;
                return Ok(());
            }
            let isNonRefWhichIsLoneAltAllele = alternativeAlleleCount == 1 && {
                let nr = nonRef(env)?;
                let nr = env.auto_local(nr);
                invoke!(
                    env,
                    allele,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[(&*nr).into()]
                )?
                .z()?
            };
            let isPlausible = afCalculationResult.passesThreshold(
                env,
                allele,
                self.standardConfidenceForCalling,
            )?;
            let isSpuriousSpanningDeletion = spanning.isSpanningDeletion(env, allele)?
                && !self.isVcCoveredByDeletion(env, vc)?;
            let toOutput = (isPlausible
                || self.policy.forceKeepAlleleWithEnv(env, allele)?
                || isNonRefWhichIsLoneAltAllele
                || invoke!(
                    env,
                    forcedAlleles,
                    "contains",
                    "(Ljava/lang/Object;)Z",
                    &[allele.into()]
                )?
                .z()?)
                && !isSpuriousSpanningDeletion;
            siteIsMonomorphic &= !isPlausible || isSpuriousSpanningDeletion;
            if toOutput {
                invoke!(
                    env,
                    &outputAlleles,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[allele.into()]
                )?;
                let count = afCalculationResult.getAlleleCountAtMLE(env, allele)?;
                let ac = integer(env, count)?;
                let ac = env.auto_local(ac);
                invoke!(
                    env,
                    &mleCounts,
                    "add",
                    "(Ljava/lang/Object;)Z",
                    &[(&*ac).into()]
                )?;
            }
            Ok(())
        })?;
        Ok(OutputAlleleSubset {
            alleles: outputAlleles,
            siteIsMonomorphic,
            mleCounts,
        })
    }
}

const TOO_LONG_PL: i32 = 100_000;
const VCB: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";

/// Arguments for the three-argument calculateGenotypes call made by
/// GenotypeGVCFs. The caller passes no genotype prior or given alleles.
pub struct GenotypingArguments {
    pub samplePloidy: i32,
    pub maxAlternateAlleles: i32,
    pub usePosteriorProbabilitiesToCalculateQual: bool,
    pub attributes: CallAttributes,
}

/// Separate likelihood calculation and diagnostics
/// from the decision to emit a site. The caller owns their traversal state.
pub trait GenotypingOperations<'j> {
    fn genotypeAssignmentMethod(&self) -> crate::genotype_assignment_method::GenotypeAssignmentMethod {
        use crate::genotype_assignment_method::GenotypeAssignmentMethod::*;
        if self.usePLsToAssign() { USE_PLS_TO_ASSIGN } else { PREFER_PLS }
    }
    fn usePLsToAssign(&self) -> bool {
        false
    }
    fn warn(&mut self, env: &mut JNIEnv<'j>, message: &str, once: bool) -> HtsResult<()>;
    fn calculate(
        &mut self,
        env: &mut JNIEnv<'j>,
        reducedVC: &JObject,
        defaultPloidy: i32,
    ) -> HtsResult<AFCalculationResult<'j>>;
}

fn genotypes<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()?)
}
pub(crate) fn anyGenotype(
    env: &mut JNIEnv,
    items: &JObject,
    mut predicate: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<bool>,
) -> HtsResult<bool> {
    let iter = invoke!(env, items, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let iter = env.auto_local(iter);
    while invoke!(env, &iter, "hasNext", "()Z", &[])?.z()? {
        let item = invoke!(env, &iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let item = env.auto_local(item);
        if predicate(env, &item)? {
            return Ok(true);
        }
    }
    Ok(false)
}
/// Keep the sequential stream's left-to-right reduction. A NaN denotes
/// a missing posterior and is also the identity of the empty reduction.
pub fn phredNoVariantPosteriorProbability(
    env: &mut JNIEnv,
    alleles: &JObject,
    gc: &JObject,
) -> HtsResult<f64> {
    let mut total = f64::NAN;
    forEach(env, gc, |env, genotype| {
        let p = env.with_local_frame(24, |env| extractPNoAlt(env, alleles, genotype))?;
        if !p.is_nan() {
            total = if total.is_nan() { p } else { total + p };
        }
        Ok(())
    })?;
    Ok(total)
}

fn extractPNoAlt(env: &mut JNIEnv, alleles: &JObject, gt: &JObject) -> HtsResult<f64> {
    let gp = crate::variant_context_getters::getAttributeAsDoubleArray(env, gt, "GP", f64::NAN)?;
    extractPNoAltFromPosteriors(env, alleles, gt, gp.as_deref().unwrap_or(&[f64::NAN]))
}

fn extractPNoAltFromPosteriors(
    env: &mut JNIEnv,
    alleles: &JObject,
    gt: &JObject,
    posteriors: &[f64],
) -> HtsResult<f64> {
    use crate::{
        genotype_index_calculator::in_process::alleleCountsToIndex, quality_utils::phredSum,
    };
    fn at(env: &mut JNIEnv, a: &[f64], i: i32) -> HtsResult<f64> {
        if let Some(value) = a.get(i as usize) {
            return Ok(*value);
        }
        env.throw_new(
            "java/lang/ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", a.len()),
        )?;
        Err(jni::errors::Error::JavaException.into())
    }
    fn capped(env: &mut JNIEnv, a: &[f64]) -> HtsResult<f64> {
        let phred = phredSum(env, a)?;
        Ok(env
            .call_static_method(
                "java/lang/Math",
                "max",
                "(DD)D",
                &[0.0_f64.into(), phred.into()],
            )?
            .d()?)
    }

    let span = env
        .get_static_field(
            "htsjdk/variant/variantcontext/Allele",
            "SPAN_DEL",
            "Lhtsjdk/variant/variantcontext/Allele;",
        )?
        .l()?;
    let reference = if !invoke!(
        env,
        alleles,
        "contains",
        "(Ljava/lang/Object;)Z",
        &[(&span).into()]
    )?
    .z()?
    {
        at(env, posteriors, 0)?
    } else {
        let ploidy = invoke!(env, gt, "getPloidy", "()I", &[])?.i()?;
        let index = invoke!(
            env,
            alleles,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&span).into()]
        )?
        .i()?;
        let mut non_variant = Vec::new();
        for n in 0..=ploidy {
            let i = alleleCountsToIndex(env, ploidy, [(0, ploidy - n), (index, n)].into_iter())?;
            non_variant.push(at(env, posteriors, i)?);
        }
        capped(env, &non_variant)?
    };
    Ok(reference - capped(env, posteriors)?)
}

fn hasPosteriors(env: &mut JNIEnv, gc: &JObject) -> HtsResult<bool> {
    let key = env.new_string("GP")?;
    let key = env.auto_local(key);
    anyGenotype(env, gc, |env, g| {
        Ok(invoke!(
            env,
            g,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&*key).into()]
        )?
        .z()?)
    })
}
pub(crate) fn setGenotypes(env: &mut JNIEnv, builder: &JObject, gs: &JObject) -> HtsResult<()> {
    invoke!(env,builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[gs.into()])?;
    Ok(())
}
fn makeVC<'j>(env: &mut JNIEnv<'j>, builder: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}
fn log10PError(env: &mut JNIEnv, builder: &JObject, value: f64) -> HtsResult<()> {
    invoke!(
        env,
        builder,
        "log10PError",
        "(D)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[value.into()]
    )?;
    Ok(())
}
use crate::{genotype_prior_calculator::GenotypePriorCalculator, haplotype_event::Event};

fn subset<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    defaultPloidy: i32,
    keep: &JObject,
    method: crate::allele_subsetting_utils::subset::GenotypeAssignmentMethod,
    gpc: Option<&GenotypePriorCalculator>,
) -> HtsResult<JObject<'j>> {
    use crate::allele_subsetting_utils::subset::GenotypeAssignmentMethod;
    if invoke!(env, keep, "size", "()I", &[])?.i()? == 1 {
        crate::gatk_variant_context_utils::subsetToRefOnly(env, vc, defaultPloidy)
    } else if matches!(method, GenotypeAssignmentMethod::UsePosteriorProbabilities) {
        let original = genotypes(env, vc)?;
        let original = env.auto_local(original);
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let alleles = env.auto_local(alleles);
        crate::allele_subsetting_utils::subsetAllelesWithPriors(
            env,
            &original,
            defaultPloidy,
            &alleles,
            keep,
            gpc,
        )
    } else {
        crate::allele_subsetting_utils::subsetAllelesWithMethod(env, vc, defaultPloidy, keep, method)
    }
}

impl<P: GenotypingPolicy> GenotypingEngine<P> {
    pub fn cannotBeGenotyped<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        ops: &mut impl GenotypingOperations<'j>,
    ) -> HtsResult<bool> {
        // HTSJDK class bundled with GATK 4.7. This is a constant inlined by javac.
        const MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED: i32 = 50;
        let tooMany = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?
            > MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED;
        if !tooMany {
            let first = genotypes(env, vc)?;
            let insufficient = anyGenotype(env, &first, |env, g| {
                Ok(!(invoke!(env, g, "isNoCall", "()Z", &[])?.z()?
                    || invoke!(env, g, "isHomRef", "()Z", &[])?.z()?
                    || invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()?))
            })?;
            if !insufficient {
                let second = genotypes(env, vc)?;
                if anyGenotype(env, &second, |env, g| {
                    Ok(invoke!(env, g, "hasLikelihoods", "()Z", &[])?.z()?)
                })? {
                    return Ok(false);
                }
            }
        }
        let contig = vcContig(env, vc)?;
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        let msg = if tooMany {
            format!("Attempting to genotype more than {MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED} alleles. Site will be skipped at location {contig}:{start}")
        } else {
            format!("Some genotypes contained insufficient data to recalculate site and allele qualities. Site will be skipped at location {contig}:{start}")
        };
        ops.warn(env, &msg, false)?;
        Ok(true)
    }
    pub fn calculateGenotypes<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        args: &GenotypingArguments,
        spanning: &SpanningDeletionAlleles,
        ops: &mut impl GenotypingOperations<'j>,
    ) -> HtsResult<JObject<'j>> {
        self.calculateGenotypesWithPriors(env, vc, args, spanning, ops, None, &[])
    }

    /// The full GATK overload. A reduced context is only used to estimate
    /// allele frequencies. Given alleles always match the original context.
    #[allow(clippy::too_many_arguments)]
    pub fn calculateGenotypesWithPriors<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        args: &GenotypingArguments,
        spanning: &SpanningDeletionAlleles,
        ops: &mut impl GenotypingOperations<'j>,
        gpc: Option<&GenotypePriorCalculator>,
        givenAlleles: &[Event],
    ) -> HtsResult<JObject<'j>> {
        if self.cannotBeGenotyped(env, vc, ops)?
            || invoke!(env, vc, "getNSamples", "()I", &[])?.i()? == 0
        {
            return Ok(JObject::null());
        }
        let defaultPloidy = args.samplePloidy;
        let maxAltAlleles = args.maxAlternateAlleles;
        let alts = invoke!(env, vc, "getAlternateAlleles", "()Ljava/util/List;", &[])?.l()?;
        let reduced;
        let reducedVC = if maxAltAlleles < invoke!(env, &alts, "size", "()I", &[])?.i()? {
            let keep = crate::allele_subsetting_utils::calculateMostLikelyAlleles(
                env,
                vc,
                defaultPloidy,
                maxAltAlleles,
                false,
            )?;
            let gs = subset(
                env, vc, defaultPloidy, &keep,
                crate::allele_subsetting_utils::subset::GenotypeAssignmentMethod::BestMatchToOriginal,
                gpc,
            )?;
            let b = env.new_object(
                VCB,
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[vc.into()],
            )?;
            invoke!(
                env,
                &b,
                "alleles",
                "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&keep).into()]
            )?;
            setGenotypes(env, &b, &gs)?;
            reduced = makeVC(env, &b)?;
            &reduced
        } else {
            vc
        };

        let n = invoke!(env, reducedVC, "getNAlleles", "()I", &[])?.i()?;
        let maxPloidy = invoke!(
            env,
            reducedVC,
            "getMaxPloidy",
            "(I)I",
            &[defaultPloidy.into()]
        )?
        .i()?;
        let maxPLLength = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypeLikelihoods",
                "numLikelihoods",
                "(II)I",
                &[n.into(), maxPloidy.into()],
            )?
            .i()?;
        if maxPLLength >= TOO_LONG_PL {
            let start = invoke!(env, reducedVC, "getStart", "()I", &[])?.i()?;
            ops.warn(env,&format!("Length of PL arrays for this VC(position:{start}, alleles:{n}, ploidy:{maxPloidy}) is likely to reach {maxPLLength}, so processing may take a long time."),true)?;
        }
        let AFresult = ops.calculate(env, reducedVC, defaultPloidy)?;
        let forcedAlleles = crate::assembly_based_caller_utils::allelesConsistentWithGivenAlleles(
            env,
            givenAlleles,
            vc,
        )?;
        let output =
            self.calculateOutputAlleleSubset(env, &AFresult, vc, &forcedAlleles, spanning)?;
        let variant = !output.siteIsMonomorphic || self.policy.annotateAllSitesWithPLs();
        let log10Confidence = if variant {
            AFresult.log10ProbOnlyRefAlleleExists()
        } else {
            AFresult.log10ProbVariantPresent(env)?
        } + 0.0;
        let phredScaledConfidence = (-10.0 * log10Confidence) + 0.0;
        if !self.passesEmitThreshold(phredScaledConfidence, output.siteIsMonomorphic)
            && !self.emitAllActiveSites()
            && noAllelesOrFirstAlleleIsNotNonRef(env, &output.alleles)?
            && (givenAlleles.is_empty() || invoke!(env, &forcedAlleles, "isEmpty", "()Z", &[])?.z()?)
        {
            return Ok(JObject::null());
        }
        if !self.emitAllActiveSites()
            && invoke!(env, &output.alleles, "size", "()I", &[])?.i()? == 1
        {
            let first = invoke!(
                env,
                &output.alleles,
                "get",
                "(I)Ljava/lang/Object;",
                &[0.into()]
            )?
            .l()?;
            let span = env
                .get_static_field(
                    "htsjdk/variant/variantcontext/Allele",
                    "SPAN_DEL",
                    "Lhtsjdk/variant/variantcontext/Allele;",
                )?
                .l()?;
            if invoke!(
                env,
                &span,
                "equals",
                "(Ljava/lang/Object;)Z",
                &[(&first).into()]
            )?
            .z()?
            {
                return Ok(JObject::null());
            }
        }

        let reference = invoke!(
            env,
            vc,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[]
        )?
        .l()?;
        let outputAlleles = output.outputAlleles(env, &reference)?;
        self.recordDeletions(env, vc, &outputAlleles)?;
        let source = env.new_string(self.policy.callSourceString())?;
        let contig = invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?;
        let start = i64::from(invoke!(env, vc, "getStart", "()I", &[])?.i()?);
        let end = i64::from(invoke!(env, vc, "getEnd", "()I", &[])?.i()?);
        let builder = env.new_object(
            VCB,
            "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
            &[
                (&source).into(),
                (&contig).into(),
                start.into(),
                end.into(),
                (&outputAlleles).into(),
            ],
        )?;
        log10PError(env, &builder, log10Confidence)?;
        if !self.passesCallThreshold(phredScaledConfidence) {
            let filter = env.new_string(crate::gatk_vcf_constants::LOW_QUAL_FILTER_NAME)?;
            invoke!(
                env,
                &builder,
                "filter",
                "(Ljava/lang/String;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
                &[(&filter).into()]
            )?;
        }
        use crate::allele_subsetting_utils::subset::GenotypeAssignmentMethod;
        use crate::genotype_assignment_method::GenotypeAssignmentMethod as Method;
        let method = match ops.genotypeAssignmentMethod() {
            Method::USE_PLS_TO_ASSIGN => GenotypeAssignmentMethod::UsePLsToAssign,
            Method::PREFER_PLS => GenotypeAssignmentMethod::PreferPLs,
            Method::BEST_MATCH_TO_ORIGINAL => GenotypeAssignmentMethod::BestMatchToOriginal,
            Method::SET_TO_NO_CALL_NO_ANNOTATIONS => GenotypeAssignmentMethod::SetToNoCallNoAnnotations,
            Method::SET_TO_NO_CALL => GenotypeAssignmentMethod::SetToNoCall,
            // Neither case changes the genotype after the common no-data rule.
            Method::DO_NOT_ASSIGN_GENOTYPES | Method::USE_POSTERIORS_ANNOTATION => GenotypeAssignmentMethod::KeepAssignment,
            Method::USE_POSTERIOR_PROBABILITIES => GenotypeAssignmentMethod::UsePosteriorProbabilities,
        };
        let gs = subset(env, vc, defaultPloidy, &outputAlleles, method, gpc).map_err(|mut error|{
            if matches!(ops.genotypeAssignmentMethod(),Method::USE_POSTERIOR_PROBABILITIES){
                let frames = if gpc.is_none() && givenAlleles.is_empty() { &[191, 247][..] } else { &[191][..] };
                for &line in frames {
                    error=crate::java_stack_trace::Site::new("org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypingEngine",
                        "calculateGenotypes","GenotypingEngine.java",line).native(error);
                }
            }
            error
        })?;
        if args.usePosteriorProbabilitiesToCalculateQual && hasPosteriors(env, &gs)? {
            let noVariant = phredNoVariantPosteriorProbability(env, &outputAlleles, &gs)? * -0.1;
            let qualUpdate = if variant {
                noVariant
            } else {
                crate::math_utils::log10OneMinusPow10(env, noVariant)?
            } + 0.0;
            if !qualUpdate.is_nan() {
                log10PError(env, &builder, qualUpdate)?;
            }
        }
        let all = output.outputAlleles(env, &reference)?;
        let attributes = args.attributes.composeCallAttributes(
            env,
            vc,
            output.alternativeAlleleMLECounts(),
            &AFresult,
            &all,
            &gs,
        )?;
        setGenotypes(env, &builder, &gs)?;
        invoke!(
            env,
            &builder,
            "attributes",
            "(Ljava/util/Map;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
            &[(&attributes).into()]
        )?;
        makeVC(env, &builder)
    }
}

/// The active-region path uses the caller's configured frequency calculator.
pub fn calculateSingleSampleRefVsAnyActiveStateProfileValue(
    math: &mut crate::cluster_math::ClusterMath,
    alleleFrequencyCalculator: &crate::allele_frequency_calculator::AlleleFrequencyCalculator,
    log10GenotypeLikelihoods: Option<&[f64]>,
) -> HtsResult<f64> {
    let likelihoods = log10GenotypeLikelihoods.ok_or_else(|| {
        crate::reference_types::Failure(
            3,
            "java.lang.IllegalArgumentException: the input likelihoods cannot be null".into(),
        )
    })?;
    alleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(math, likelihoods, true)
}
