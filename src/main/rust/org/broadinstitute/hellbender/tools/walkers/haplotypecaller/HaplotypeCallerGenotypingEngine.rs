//! Annotation of an HC event while read likelihoods still use the untrimmed alleles.
#![allow(non_snake_case)]

use crate::{
    assembly_based_caller_utils::EXT_COLLAPSED_TAG,
    gatk_variant_context_utils::reverseTrimAlleles,
    instance_method::invoke,
    reference_context::ReferenceContext,
    reference_memory_source::ReferenceMemorySource,
    reference_types::{text, Failure, HtsResult},
    simple_interval::SimpleInterval,
    utils_reference_bases::ReferenceBases,
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

/// The annotation closure captures the tracker, read likelihoods and optional
/// pre-filtering haplotype likelihoods for this event. It runs before any
/// reverse trimming so its likelihood keys still match the original alleles.
#[allow(clippy::too_many_arguments)]
pub fn makeAnnotatedCall<'j>(
    env: &mut JNIEnv<'j>,
    reference: &JByteArray,
    refLoc: &SimpleInterval,
    header: &JObject,
    mergedVC: &JObject,
    mergedAllelesListSizeBeforePossibleTrimming: i32,
    call: &JObject,
    annotateContext: impl FnOnce(
        &mut JNIEnv<'j>,
        &JObject,
        &mut ReferenceContext<'_, 'j>,
    ) -> HtsResult<JObject<'j>>,
) -> HtsResult<JObject<'j>> {
    let locus = env.with_local_frame(8, |env| -> HtsResult<SimpleInterval> {
        let name = text(env, mergedVC, "getContig")?;
        let start = invoke!(env, mergedVC, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, mergedVC, "getEnd", "()I", &[])?.i()?;
        SimpleInterval::new(Some(&name), start, end)
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))
    })?;
    let dictionary = invoke!(
        env,
        header,
        "getSequenceDictionary",
        "()Lhtsjdk/samtools/SAMSequenceDictionary;",
        &[]
    )?
    .l()?;
    let dictionary = env.auto_local(dictionary);
    let bases = ReferenceBases::new(env, reference, refLoc.clone())?;
    let mut data = ReferenceMemorySource::new(env, bases, &dictionary)?;
    let mut context =
        ReferenceContext::withWindow(env, Some(&mut data), Some(locus), Some(refLoc))?;
    let untrimmedResult = annotateContext(env, call, &mut context)?;
    let key = env.new_string(EXT_COLLAPSED_TAG)?;
    let key = env.auto_local(key);
    let collapsed = invoke!(
        env,
        mergedVC,
        "getAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[(&*key).into()]
    )?
    .l()?;
    let collapsed = env.auto_local(collapsed);
    if !collapsed.is_null() {
        let info = invoke!(
            env,
            &untrimmedResult,
            "getCommonInfo",
            "()Lhtsjdk/variant/variantcontext/CommonInfo;",
            &[]
        )?
        .l()?;
        let info = env.auto_local(info);
        invoke!(
            env,
            &*info,
            "putAttribute",
            "(Ljava/lang/String;Ljava/lang/Object;)V",
            &[(&*key).into(), (&*collapsed).into()]
        )?;
    }
    let alleles = invoke!(
        env,
        &untrimmedResult,
        "getAlleles",
        "()Ljava/util/List;",
        &[]
    )?
    .l()?;
    let alleles = env.auto_local(alleles);
    if invoke!(env, &*alleles, "size", "()I", &[])?.i()?
        == mergedAllelesListSizeBeforePossibleTrimming
    {
        Ok(untrimmedResult)
    } else {
        let untrimmedResult = env.auto_local(untrimmedResult);
        Ok(reverseTrimAlleles(env, &untrimmedResult)?)
    }
}

use crate::{
    allele_frequency_calculator::AlleleFrequencyCalculator,
    gatk_vcf_constants::SpanningDeletionAlleles,
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection,
    genotyping_engine::{
        CallAttributes, GenotypingArguments, GenotypingEngine, GenotypingOperations,
        GenotypingPolicy,
    },
    output_mode::OutputMode,
};

use crate::{
    reference_confidence_mode::ReferenceConfidenceMode,
    standard_caller_argument_collection::StandardCallerArgumentCollection,
};

struct ReferenceConfidencePolicy {
    referenceConfidenceMode: ReferenceConfidenceMode,
    annotateAllSitesWithPLs: bool,
}
impl GenotypingPolicy for ReferenceConfidencePolicy {
    fn callSourceString(&self) -> &'static str {
        "HC_call"
    }
    fn forceKeepAllele(&self, _allele: &JObject) -> bool {
        self.referenceConfidenceMode != ReferenceConfidenceMode::NONE
    }
    fn forceKeepAlleleWithEnv(&self, env: &mut JNIEnv, allele: &JObject) -> HtsResult<bool> {
        if self.forceKeepAllele(allele) {
            return Ok(true);
        }
        let nonRef = crate::reference_confidence_utils::nonRefAllele(env)?;
        let nonRef = env.auto_local(nonRef);
        Ok(invoke!(
            env,
            allele,
            "equals",
            "(Lhtsjdk/variant/variantcontext/Allele;Z)Z",
            &[(&*nonRef).into(), false.into()]
        )?
        .z()?)
    }
    fn annotateAllSitesWithPLs(&self) -> bool {
        self.annotateAllSitesWithPLs
    }
}

pub struct HaplotypeCallerGenotypingEngine {
    engine: GenotypingEngine<ReferenceConfidencePolicy>,
    arguments: GenotypingArguments,
    operations: Operations,
    #[cfg(feature = "jdk-math")]
    practicalAlleleCountForPloidy: HashMap<(i32, i32), i32>,
}
struct Operations {
    calculator: AlleleFrequencyCalculator,
    method: GenotypeAssignmentMethod,
    hasWarned: bool,
}
impl<'j> GenotypingOperations<'j> for Operations {
    fn genotypeAssignmentMethod(&self) -> GenotypeAssignmentMethod {
        self.method
    }
    fn warn(&mut self, e: &mut JNIEnv<'j>, msg: &str, once: bool) -> HtsResult<()> {
        if !once || !self.hasWarned {
            crate::logging_utils::log(e,"org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerGenotypingEngine","warn",msg)?;
            self.hasWarned |= once;
        }
        Ok(())
    }
    fn calculate(
        &mut self,
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        ploidy: i32,
    ) -> HtsResult<crate::af_calculation_result::AFCalculationResult<'j>> {
        self.calculator.calculate(env, vc, ploidy)
    }
}
impl HaplotypeCallerGenotypingEngine {
    pub(crate) fn forGVCF(
        env: &mut JNIEnv,
        args: &GenotypeCalculationArgumentCollection,
    ) -> HtsResult<Self> {
        Self::withPolicy(
            env,
            args,
            OutputMode::EMIT_ALL_CONFIDENT_SITES,
            ReferenceConfidenceMode::GVCF,
            true,
        )
    }

    /// Use the effective arguments after HaplotypeCallerEngine has set the
    /// reference confidence threshold and annotation policy.
    pub fn new(
        env: &mut JNIEnv,
        configuration: &StandardCallerArgumentCollection,
        referenceConfidenceMode: ReferenceConfidenceMode,
    ) -> HtsResult<Self> {
        Self::withPolicy(
            env,
            &configuration.genotypeArgs,
            configuration.outputMode,
            referenceConfidenceMode,
            configuration.annotateAllSitesWithPLs,
        )
    }

    fn withPolicy(
        env: &mut JNIEnv,
        args: &GenotypeCalculationArgumentCollection,
        outputMode: OutputMode,
        referenceConfidenceMode: ReferenceConfidenceMode,
        annotateAllSitesWithPLs: bool,
    ) -> HtsResult<Self> {
        let Some(snp) = args.snpHeterozygosity else {
            env.throw_new("java/lang/NullPointerException","Cannot invoke \"java.lang.Double.doubleValue()\" because \"genotypeArgs.snpHeterozygosity\" is null")?;
            return Err(jni::errors::Error::JavaException.into());
        };
        let calculator = AlleleFrequencyCalculator::makeCalculator(
            env,
            snp,
            args.heterozygosityStandardDeviation,
            args.indelHeterozygosity,
            args.samplePloidy,
        )?;
        Ok(Self {
            #[cfg(feature = "jdk-math")]
            practicalAlleleCountForPloidy: HashMap::new(),
            engine: GenotypingEngine::new(
                ReferenceConfidencePolicy {
                    referenceConfidenceMode,
                    annotateAllSitesWithPLs,
                },
                outputMode,
                args.standardConfidenceForCalling,
            ),
            arguments: GenotypingArguments {
                samplePloidy: args.samplePloidy,
                maxAlternateAlleles: args.maxAlternateAlleles,
                usePosteriorProbabilitiesToCalculateQual: args
                    .usePosteriorProbabilitiesToCalculateQual,
                attributes: CallAttributes {
                    doAlleleSpecificCalcs: false,
                    annotateNumberOfAllelesDiscovered: args.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED,
                },
            },
            operations: Operations {
                calculator,
                method: args.genotypeAssignmentMethod,
                hasWarned: false,
            },
        })
    }
    /// Use the per-event priors and the same given events as the assembly
    /// region. The engine keeps upstream deletions across successive events.
    pub fn calculateGenotypesForEventWithPriors<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        mergedVC: &JObject,
        genotypes: &JObject,
        gpc: Option<&GenotypePriorCalculator>,
        givenAlleles: &[crate::haplotype_event::Event],
    ) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(128, |env| {
            let builder = copyBuilder(env, mergedVC)?;
            crate::genotyping_engine::setGenotypes(env, &builder, genotypes)?;
            let vc = make(env, &builder)?;
            let class = env.find_class("htsjdk/variant/variantcontext/Allele")?;
            let spanning = SpanningDeletionAlleles::new(env, &class)?;
            self.engine.calculateGenotypesWithPriors(
                env,
                &vc,
                &self.arguments,
                &spanning,
                &mut self.operations,
                gpc,
                givenAlleles,
            )
        })
    }

    /// Assign a site without a prior calculator or given alleles.
    pub fn calculateGenotypesForEvent<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        mergedVC: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<JObject<'j>> {
        self.calculateGenotypesForEventWithPriors(env, mergedVC, genotypes, None, &[])
    }

    pub(crate) fn calculateGenotypes<'j>(
        &mut self,
        e: &mut JNIEnv<'j>,
        vc: &JObject,
    ) -> HtsResult<JObject<'j>> {
        let class = e.find_class("htsjdk/variant/variantcontext/Allele")?;
        let spanning = SpanningDeletionAlleles::new(e, &class)?;
        self.engine
            .calculateGenotypes(e, vc, &self.arguments, &spanning, &mut self.operations)
    }
}

use crate::{
    assembly_result::SharedHaplotype, genotype_index_calculator::computeMaxAcceptableAlleleCount,
};
use jni::objects::GlobalRef;
use std::collections::HashMap;

const VC_BUILDER: &str = "htsjdk/variant/variantcontext/VariantContextBuilder";
const VC_ALLELE: &str = "Lhtsjdk/variant/variantcontext/Allele;";

fn copyBuilder<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env.new_object(
        VC_BUILDER,
        "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
        &[vc.into()],
    )?)
}
fn setAlleles(env: &mut JNIEnv, builder: &JObject, alleles: &JObject) -> HtsResult<()> {
    invoke!(
        env,
        builder,
        "alleles",
        "(Ljava/util/Collection;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[alleles.into()]
    )?;
    Ok(())
}
fn make<'j>(env: &mut JNIEnv<'j>, builder: &JObject) -> HtsResult<JObject<'j>> {
    Ok(invoke!(
        env,
        builder,
        "make",
        "()Lhtsjdk/variant/variantcontext/VariantContext;",
        &[]
    )?
    .l()?)
}

pub fn replaceWithSpanDelVC<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    refAllele: &JObject,
    loc: i32,
) -> HtsResult<JObject<'j>> {
    if invoke!(env, vc, "getStart", "()I", &[])?.i()? == loc {
        return Ok(env.new_local_ref(vc)?);
    }
    env.with_local_frame_returning_local(16, |env| spanDeletion(env, vc, refAllele, loc))
}

fn spanDeletion<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    refAllele: &JObject,
    loc: i32,
) -> HtsResult<JObject<'j>> {
    let builder = copyBuilder(env, vc)?;
    invoke!(
        env,
        &builder,
        "start",
        "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[i64::from(loc).into()]
    )?;
    invoke!(
        env,
        &builder,
        "stop",
        "(J)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",
        &[i64::from(loc).into()]
    )?;
    let cls = env.find_class("htsjdk/variant/variantcontext/Allele")?;
    let array = env.new_object_array(2, &cls, JObject::null())?;
    env.set_object_array_element(&array, 0, refAllele)?;
    let span = env.get_static_field(&cls, "SPAN_DEL", VC_ALLELE)?.l()?;
    env.set_object_array_element(&array, 1, span)?;
    let alleles = env
        .call_static_method(
            "java/util/Arrays",
            "asList",
            "([Ljava/lang/Object;)Ljava/util/List;",
            &[(&array).into()],
        )?
        .l()?;
    setAlleles(env, &builder, &alleles)?;
    let noGenotypes = env
        .get_static_field(
            "htsjdk/variant/variantcontext/GenotypesContext",
            "NO_GENOTYPES",
            "Lhtsjdk/variant/variantcontext/GenotypesContext;",
        )?
        .l()?;
    invoke!(env,&builder,"genotypes","(Lhtsjdk/variant/variantcontext/GenotypesContext;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&noGenotypes).into()])?;
    make(env, &builder)
}

pub fn replaceSpanDels<'j>(
    env: &mut JNIEnv<'j>,
    eventsAtThisLoc: &JObject,
    refAllele: &JObject,
    loc: i32,
) -> HtsResult<JObject<'j>> {
    let size = invoke!(env, eventsAtThisLoc, "size", "()I", &[])?.i()?;
    let out = env.new_object("java/util/ArrayList", "(I)V", &[size.into()])?;
    for index in 0..size {
        env.with_local_frame(6, |env| -> HtsResult<()> {
            let vc = invoke!(
                env,
                eventsAtThisLoc,
                "get",
                "(I)Ljava/lang/Object;",
                &[index.into()]
            )?
            .l()?;
            let replacement = replaceWithSpanDelVC(env, &vc, refAllele, loc)?;
            invoke!(
                env,
                &out,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&replacement).into()]
            )?;
            Ok(())
        })?;
    }
    Ok(out)
}

/// Entries retain the allele mapper's encounter order, including alleles with no support.
pub type AlleleMapper = Vec<(GlobalRef, Vec<SharedHaplotype>)>;

struct AlleleScoredByHaplotypeScores<'a> {
    allele: &'a JObject<'static>,
    index: usize,
    best: f64,
    second: f64,
}
impl AlleleScoredByHaplotypeScores<'_> {
    fn compareTo(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<i32> {
        if invoke!(env, self.allele, "isReference", "()Z", &[])?.z()?
            && invoke!(env, other.allele, "isNonReference", "()Z", &[])?.z()?
        {
            return Ok(-1);
        }
        if invoke!(env, self.allele, "isNonReference", "()Z", &[])?.z()?
            && invoke!(env, other.allele, "isReference", "()Z", &[])?.z()?
        {
            return Ok(1);
        }
        if self.best > other.best {
            return Ok(-1);
        }
        if self.best < other.best {
            return Ok(1);
        }
        // Java uses Double.equals only for the second score.
        if self.second.to_bits() != other.second.to_bits()
            && !(self.second.is_nan() && other.second.is_nan())
        {
            return Ok(if self.second > other.second { -1 } else { 1 });
        }
        Ok(invoke!(
            env,
            self.allele,
            "compareTo",
            "(Ljava/lang/Object;)I",
            &[other.allele.into()]
        )?
        .i()?)
    }
}

pub fn whichAllelesToKeepBasedonHapScores<'j>(
    env: &mut JNIEnv<'j>,
    mapper: &[(GlobalRef, Vec<SharedHaplotype>)],
    desiredNumOfAlleles: i32,
) -> HtsResult<JObject<'j>> {
    let count = desiredNumOfAlleles.max(0) as usize;
    let mut retained = vec![mapper.len() <= count; mapper.len()];
    if mapper.len() > count {
        // PriorityQueue insertion and poll order matter for ties and special floating values.
        let mut queue = Vec::with_capacity(mapper.len());
        for (index, (allele, haplotypes)) in mapper.iter().enumerate() {
            let mut scores: Vec<_> = haplotypes.iter().map(|h| h.borrow().getScore()).collect();
            // Double natural order treats all NaNs as equal, after positive infinity.
            scores.sort_by(|a, b| match (a.is_nan(), b.is_nan()) {
                (false, false) => a.total_cmp(b),
                (x, y) => x.cmp(&y),
            });
            queue.push(AlleleScoredByHaplotypeScores {
                allele: allele.as_obj(),
                index,
                best: scores.pop().unwrap_or(f64::NEG_INFINITY),
                second: scores.pop().unwrap_or(f64::NEG_INFINITY),
            });
            let mut child = index;
            while child > 0 {
                let parent = (child - 1) / 2;
                if queue[child].compareTo(env, &queue[parent])? >= 0 {
                    break;
                }
                queue.swap(child, parent);
                child = parent;
            }
        }
        for _ in 0..count {
            retained[queue.swap_remove(0).index] = true;
            let mut parent = 0;
            while parent < queue.len() / 2 {
                let mut child = 2 * parent + 1;
                if child + 1 < queue.len() && queue[child].compareTo(env, &queue[child + 1])? > 0 {
                    child += 1;
                }
                if queue[parent].compareTo(env, &queue[child])? <= 0 {
                    break;
                }
                queue.swap(child, parent);
                parent = child;
            }
        }
    }
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    for ((allele, _), keep) in mapper.iter().zip(retained) {
        if keep {
            invoke!(
                env,
                &list,
                "add",
                "(Ljava/lang/Object;)Z",
                &[allele.as_obj().into()]
            )?;
        }
    }
    Ok(list)
}

pub fn removeExcessAltAllelesFromVC<'j>(
    env: &mut JNIEnv<'j>,
    inputVC: &JObject,
    allelesToKeep: &JObject,
) -> HtsResult<JObject<'j>> {
    let invalid = |msg: &str| Failure(3, format!("java.lang.IllegalArgumentException: {msg}"));
    if allelesToKeep.is_null() {
        return Err(invalid("alleles to keep is null"));
    }
    env.with_local_frame_returning_local(16, |env| {
        if invoke!(
            env,
            allelesToKeep,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[(&JObject::null()).into()]
        )?
        .z()?
        {
            return Err(invalid("alleles to keep contains null elements"));
        }
        let iterator = invoke!(
            env,
            allelesToKeep,
            "iterator",
            "()Ljava/util/Iterator;",
            &[]
        )?
        .l()?;
        loop {
            if !invoke!(env, &iterator, "hasNext", "()Z", &[])?.z()? {
                return Err(invalid("alleles to keep doesn't contain reference allele!"));
            }
            let next = invoke!(env, &iterator, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let next = env.auto_local(next);
            if invoke!(env, &*next, "isReference", "()Z", &[])?.z()? {
                break;
            }
        }
        let all = invoke!(env, inputVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        if !invoke!(
            env,
            &all,
            "containsAll",
            "(Ljava/util/Collection;)Z",
            &[allelesToKeep.into()]
        )?
        .z()?
        {
            return Err(invalid(
                "alleles to keep is not a subset of input VC alleles",
            ));
        }
        if invoke!(env, &all, "size", "()I", &[])?.i()?
            == invoke!(env, allelesToKeep, "size", "()I", &[])?.i()?
        {
            return Ok(env.new_local_ref(inputVC)?);
        }
        // HTSJDK exposes the original list. Retention also mutates the input context.
        let builder = copyBuilder(env, inputVC)?;
        let original = invoke!(env, inputVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        invoke!(
            env,
            &original,
            "retainAll",
            "(Ljava/util/Collection;)Z",
            &[allelesToKeep.into()]
        )?;
        setAlleles(env, &builder, &original)?;
        make(env, &builder)
    })
}

/// Use the engine's allele-count cache. Key both inputs to avoid carrying a
/// previous genotype limit into a run configured with a different maximum.
pub fn removeAltAllelesIfTooManyGenotypes<'j>(
    env: &mut JNIEnv<'j>,
    ploidy: i32,
    mapper: &mut AlleleMapper,
    mergedVC: &JObject,
    maxGenotypeCountToEnumerate: i32,
    practicalAlleleCountForPloidy: &mut HashMap<(i32, i32), i32>,
) -> HtsResult<JObject<'j>> {
    let original = mapper.len() as i32;
    // Compute this pure bound once. The JNI math worker otherwise repeats
    // the same factorial, logarithm and binomial calls at every event.
    use std::collections::hash_map::Entry;
    let limit = match practicalAlleleCountForPloidy.entry((ploidy, maxGenotypeCountToEnumerate)) {
        Entry::Occupied(entry) => *entry.get(),
        Entry::Vacant(entry) => *entry.insert(
            computeMaxAcceptableAlleleCount(ploidy, maxGenotypeCountToEnumerate)
                .map_err(|e| Failure(3, e))?,
        ),
    };
    if original <= limit {
        return Ok(env.new_local_ref(mergedVC)?);
    }
    env.with_local_frame_returning_local(24, |env| {
        trimAlleles(env, mapper, mergedVC, ploidy, original, limit)
    })
}

fn trimAlleles<'j>(
    env: &mut JNIEnv<'j>,
    mapper: &mut AlleleMapper,
    mergedVC: &JObject,
    ploidy: i32,
    original: i32,
    limit: i32,
) -> HtsResult<JObject<'j>> {
    let retained = whichAllelesToKeepBasedonHapScores(env, mapper, limit)?;
    let mut index = 0;
    while index < mapper.len() {
        if invoke!(
            env,
            &retained,
            "contains",
            "(Ljava/lang/Object;)Z",
            &[mapper[index].0.as_obj().into()]
        )?
        .z()?
        {
            index += 1;
        } else {
            mapper.remove(index);
        }
    }
    let contig = text(env, mergedVC, "getContig")?;
    let start = invoke!(env, mergedVC, "getStart", "()I", &[])?.i()?;
    let end = invoke!(env, mergedVC, "getEnd", "()I", &[])?.i()?;
    let interval =
        SimpleInterval::new(Some(&contig), start, end).map_err(|e| Failure(3, e.to_string()))?;
    let location = env.new_string(interval.to_string())?;
    let mut boxed = |v: i32| {
        env.call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[v.into()],
        )?
        .l()
    };
    let p = boxed(ploidy)?;
    let n = boxed(original)?;
    let k = boxed(limit)?;
    let message=crate::logging_utils::format(env,"At position %s removed alt alleles where ploidy is %d and original allele count is %d, whereas after trimming the allele count becomes %d. Alleles kept are:%s",&[&location,&p,&n,&k,&retained])?;
    crate::logging_utils::log(env,"org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerGenotypingEngine","warn",&message)?;
    removeExcessAltAllelesFromVC(env, mergedVC, &retained)
}

use crate::called_haplotypes::{CalledHaplotypeSet, CalledHaplotypes};
use std::{cell::RefCell, rc::Rc};

/// Region-local calls accumulated by assignGenotypeLikelihoods.
pub struct GenotypingCalls {
    calledHaplotypes: Rc<RefCell<CalledHaplotypeSet>>,
    returnCalls: GlobalRef,
}
impl GenotypingCalls {
    pub fn new(env: &mut JNIEnv) -> HtsResult<Self> {
        let calledHaplotypes = Rc::new(RefCell::new(CalledHaplotypeSet::new(env)?));
        let calls = env.new_object("java/util/ArrayList", "()V", &[])?;
        let calls = env.auto_local(calls);
        Ok(Self {
            calledHaplotypes,
            returnCalls: env.new_global_ref(&*calls)?,
        })
    }
    pub fn calls(&self) -> &JObject<'static> {
        self.returnCalls.as_obj()
    }
    pub fn haplotypes(&self) -> &Rc<RefCell<CalledHaplotypeSet>> {
        &self.calledHaplotypes
    }

    /// The annotation may trim the alleles. Collect supporting haplotypes
    /// from the untrimmed call only after annotating read support.
    pub fn addCall<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        call: &JObject,
        annotatedCall: &JObject,
        alleleMapper: &AlleleMapper,
        withBamOut: bool,
        annotateReadLikelihoodsWithSupportedAlleles: impl FnOnce(
            &mut JNIEnv<'j>,
            &JObject,
        ) -> HtsResult<()>,
    ) -> HtsResult<()> {
        invoke!(
            env,
            self.calls(),
            "add",
            "(Ljava/lang/Object;)Z",
            &[annotatedCall.into()]
        )?;
        if withBamOut {
            annotateReadLikelihoodsWithSupportedAlleles(env, call)?;
        }
        let alleles = invoke!(env, call, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let alleles = env.auto_local(alleles);
        let n = invoke!(env, &*alleles, "size", "()I", &[])?.i()?;
        for i in 0..n {
            let key = invoke!(env, &*alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let key = env.auto_local(key);
            for (allele, haps) in alleleMapper {
                if invoke!(
                    env,
                    &*key,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[allele.as_obj().into()]
                )?
                .z()?
                {
                    let mut set = self.calledHaplotypes.borrow_mut();
                    for h in haps {
                        set.add(env, h)?;
                    }
                    break;
                }
            }
        }
        Ok(())
    }
    pub fn finish<'j>(
        self,
        env: &mut JNIEnv<'j>,
        doPhysicalPhasing: bool,
        phaseCalls: impl FnOnce(
            &mut JNIEnv<'j>,
            &JObject,
            &Rc<RefCell<CalledHaplotypeSet>>,
        ) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<CalledHaplotypes> {
        if doPhysicalPhasing {
            let phased = phaseCalls(env, self.calls(), &self.calledHaplotypes)?;
            let phased = env.auto_local(phased);
            CalledHaplotypes::new(env, &phased, self.calledHaplotypes)
        } else {
            CalledHaplotypes::new(env, self.returnCalls.as_obj(), self.calledHaplotypes)
        }
    }
}

/// Emit reference confidence after retaining overlapping read likelihoods.
pub fn addNonRefSymbolicAllele<'j>(
    env: &mut JNIEnv<'j>,
    mergedVC: &JObject,
    readAlleleLikelihoods: &mut impl crate::allele_likelihoods::NonRefAlleleLikelihoods,
    mergedAllelesListSizeBeforePossibleTrimming: &mut i32,
) -> HtsResult<JObject<'j>> {
    let merged = crate::reference_confidence_utils::addNonRefSymbolicAllele(env, mergedVC)?;
    let nonRef = crate::reference_confidence_utils::nonRefAllele(env)?;
    let nonRef = env.auto_local(nonRef);
    readAlleleLikelihoods.addNonReferenceAllele(env, &nonRef)?;
    *mergedAllelesListSizeBeforePossibleTrimming =
        mergedAllelesListSizeBeforePossibleTrimming.wrapping_add(1);
    Ok(merged)
}

use crate::sam_record_read::{Methods, ReadData};

fn softUnclippedReadOverlapsInterval(
    read: &mut ReadData,
    target: &SimpleInterval,
    contig: &JObject,
) -> HtsResult<bool> {
    use crate::read_utils::{getSoftEnd, getSoftStart};
    let name = read.getContig()?;
    if name.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"String.equalsIgnoreCase(String)\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getContig()\" is null".into()));
    }
    if !invoke!(
        read.env,
        &name,
        "equalsIgnoreCase",
        "(Ljava/lang/String;)Z",
        &[contig.into()]
    )?
    .z()?
    {
        return Ok(false);
    }
    let start = read.getStart()?;
    let cigar = read.getCigarElementsWith(|op, len| {
        crate::cigar_utils::operation(if op == "EQ" { b'=' } else { op.as_bytes()[0] }, len)
    })?;
    let left = getSoftStart(start, &cigar);
    if left > target.getEnd() {
        return Ok(false);
    }
    let right = getSoftEnd(read.getEnd()?, &cigar);
    Ok(right >= target.getStart() && left <= right)
}

type ReadPredicate = fn(&mut ReadData, &SimpleInterval, &JObject) -> HtsResult<bool>;

fn composeReadQualifiesForGenotypingPredicate(applyBQD: bool, applyFRD: bool) -> ReadPredicate {
    if applyBQD || applyFRD {
        softUnclippedReadOverlapsInterval
    } else {
        |read, target, contig| {
            let name = read.getContig()?;
            // SimpleInterval.overlaps(read), in this direction: a read may
            // span zero reference bases after alignment.
            Ok(!name.is_null()
                && invoke!(
                    read.env,
                    contig,
                    "equals",
                    "(Ljava/lang/Object;)Z",
                    &[(&name).into()]
                )?
                .z()?
                && target.getStart() <= read.getEnd()?
                && read.getStart()? <= target.getEnd())
        }
    }
}

// Bind only immutable method IDs and global class/constant handles.
// Each read, header and coordinate remains local to the current operation.
fn overlapMethods<'m>(
    env: &mut JNIEnv,
    methods: &'m mut Option<Methods>,
) -> HtsResult<&'m Methods> {
    if methods.is_none() {
        *methods = Some(Methods::new(env)?);
    }
    Ok(methods.as_ref().expect("SAM methods initialized"))
}

/// retainEvidence step of assignGenotypeLikelihoods, after allele trimming
/// and marginalization but before any contamination downsampling.
#[allow(clippy::too_many_arguments)]
pub fn retainEvidenceForGenotyping(
    env: &mut JNIEnv,
    mergedVC: &JObject,
    sequenceDictionary: &JObject,
    informativeReadOverlapMargin: i32,
    applyBQD: bool,
    applyFRD: bool,
    likelihoods: &mut crate::allele_likelihoods::GenotypingLikelihoods,
    readsBySample: &[&[GlobalRef]],
) -> HtsResult<()> {
    retainEvidenceForGenotypingWithMethods(
        &mut None,
        env,
        mergedVC,
        sequenceDictionary,
        informativeReadOverlapMargin,
        applyBQD,
        applyFRD,
        likelihoods,
        readsBySample,
    )
}

#[allow(clippy::too_many_arguments)]
fn retainEvidenceForGenotypingWithMethods(
    bindings: &mut Option<Methods>,
    env: &mut JNIEnv,
    mergedVC: &JObject,
    sequenceDictionary: &JObject,
    informativeReadOverlapMargin: i32,
    applyBQD: bool,
    applyFRD: bool,
    likelihoods: &mut crate::allele_likelihoods::GenotypingLikelihoods,
    readsBySample: &[&[GlobalRef]],
) -> HtsResult<()> {
    let readQualifiesForGenotypingPredicate =
        composeReadQualifiesForGenotypingPredicate(applyBQD, applyFRD);
    let target = env.with_local_frame(12, |env| -> HtsResult<SimpleInterval> {
        let contig = text(env, mergedVC, "getContig")?;
        let start = invoke!(env, mergedVC, "getStart", "()I", &[])?.i()?;
        let end = invoke!(env, mergedVC, "getEnd", "()I", &[])?.i()?;
        let invalid = |e: crate::simple_interval::IntervalError| {
            Failure(3, format!("java.lang.IllegalArgumentException: {e}"))
        };
        let interval = SimpleInterval::new(Some(&contig), start, end).map_err(invalid)?;
        let name = env.new_string(&contig)?;
        let record = invoke!(
            env,
            sequenceDictionary,
            "getSequence",
            "(Ljava/lang/String;)Lhtsjdk/samtools/SAMSequenceRecord;",
            &[(&name).into()]
        )?
        .l()?;
        let length = if record.is_null() {
            None
        } else {
            Some(invoke!(env, &record, "getSequenceLength", "()I", &[])?.i()?)
        };
        crate::simple_interval::with_dictionary::expandWithinContig(
            &interval,
            informativeReadOverlapMargin,
            Some(&|_| length),
        )
        .map_err(invalid)?
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
    })?;
    retainOverlappingEvidence(
        bindings,
        env,
        likelihoods,
        readsBySample,
        &target,
        readQualifiesForGenotypingPredicate,
    )?;
    likelihoods.setVariantCallingSubsetUsed(target);
    Ok(())
}

use crate::allele_likelihoods::SampleEvidenceBatch;

/// Annotation uses read.overlaps(loc), unlike the target-first genotyping
/// predicate. Preserve the JDK HashMap encounter order for addEvidence.
pub fn overlappingFilteredReads<'a>(
    env: &mut JNIEnv,
    perSampleFilteredReadList: &[SampleEvidenceBatch<'a>],
    loc: &SimpleInterval,
) -> HtsResult<Vec<SampleEvidenceBatch<'a>>> {
    overlappingFilteredReadsWithMethods(
        &mut None,
        env,
        perSampleFilteredReadList,
        loc,
    )
}

fn overlappingFilteredReadsWithMethods<'a>(
    bindings: &mut Option<Methods>,
    env: &mut JNIEnv,
    perSampleFilteredReadList: &[SampleEvidenceBatch<'a>],
    loc: &SimpleInterval,
) -> HtsResult<Vec<SampleEvidenceBatch<'a>>> {
    use ruhtsjdk::htsjdk::samtools::util::CoordMath;
    use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::HashMap as JdkMap};

    let count = perSampleFilteredReadList.len();
    // No record requires a SAM method binding when all sample lists are empty.
    // Leave an out-of-range capacity to the original Java constructor.
    let first = if count > i32::MAX as usize {
        0
    } else if let Some(i) = perSampleFilteredReadList.iter().position(|b| !b.ids.is_empty()) {
        i
    } else {
        return Ok(Vec::new());
    };
    env.with_local_frame(12, |env| -> HtsResult<_> {
        // HashMap.put cannot request a tree bin before its ninth distinct
        // key. Keep the original JDK implementation for larger input maps.
        let javaOrder = if count > 8 {
            Some(env.new_object("java/util/HashMap", "(I)V", &[(count as i32).into()])?)
        } else {
            None
        };
        let mut selected = Vec::new();
        let contig = env.new_string(loc.getContig())?;
        let methods = overlapMethods(env, bindings)?;
        for batch in &perSampleFilteredReadList[first..] {
            if batch.ids.is_empty() {
                continue;
            }
            let mut ids = Vec::with_capacity(batch.ids.len());
            for &id in &batch.ids {
                let record = batch
                    .reads
                    .get(id)
                    .ok_or_else(|| Failure(3, format!("Missing SAM record for evidence {id}")))?;
                let keep = env.with_local_frame(10, |env| -> HtsResult<bool> {
                    let local = env.new_local_ref(record)?;
                    let mut read = ReadData::new(env, methods, local)?;
                    let name = read.getContig()?;
                    if name.is_null()
                        || !invoke!(
                            read.env,
                            &name,
                            "equals",
                            "(Ljava/lang/Object;)Z",
                            &[(&contig).into()]
                        )?
                        .z()?
                    {
                        return Ok(false);
                    }
                    let start = read.getStart()?;
                    let end = read.getEnd()?;
                    Ok(CoordMath::overlaps(start, end, loc.getStart(), loc.getEnd()))
                })?;
                if keep {
                    ids.push(id);
                }
            }
            if ids.is_empty() {
                continue;
            }
            if let Some(order) = &javaOrder {
                env.with_local_frame(6, |env| -> HtsResult<()> {
                    let chars = env.new_char_array(batch.name.len() as i32)?;
                    env.set_char_array_region(&chars, 0, &batch.name)?;
                    let name = env.new_object("java/lang/String", "([C)V", &[(&chars).into()])?;
                    let value = env
                        .call_static_method(
                            "java/lang/Integer",
                            "valueOf",
                            "(I)Ljava/lang/Integer;",
                            &[(selected.len() as i32).into()],
                        )?
                        .l()?;
                    invoke!(
                        env,
                        order,
                        "put",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[(&name).into(), (&value).into()]
                    )?;
                    Ok(())
                })?;
            }
            let entry = SampleEvidenceBatch {
                name: batch.name.clone(),
                reads: batch.reads,
                ids,
            };
            if count == 1 {
                return Ok(vec![entry]);
            }
            selected.push(Some(entry));
        }
        let Some(order) = javaOrder else {
            if selected.len() < 2 {
                return Ok(selected.into_iter().flatten().collect());
            }
            // Map capacity is based on the unfiltered input. Inserting the
            // UTF-16 names in encounter order also preserves replacements.
            let mut map = JdkMap::withCapacity(count as i32).expect("nonnegative capacity");
            for (i, item) in selected.iter().enumerate() {
                let name = &item.as_ref().expect("unconsumed batch").name;
                map.put(JStr::from_slice(name), i).expect("at most eight keys");
            }
            let ordered = map.values().expect("at most eight keys");
            return Ok(ordered.map(|&i| selected[i].take().expect("unique map entry")).collect());
        };
        let values = invoke!(env, &order, "values", "()Ljava/util/Collection;", &[])?.l()?;
        let iterator = invoke!(env, &values, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut result = Vec::with_capacity(selected.len());
        while invoke!(env, &iterator, "hasNext", "()Z", &[])?.z()? {
            let index = invoke!(env, &iterator, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let index = env.auto_local(index);
            let n = invoke!(env, &*index, "intValue", "()I", &[])?.i()? as usize;
            result.push(selected[n].take().expect("unique map entry"));
        }
        Ok(result)
    })
}

fn retainOverlappingEvidence(
    bindings: &mut Option<Methods>,
    env: &mut JNIEnv,
    likelihoods: &mut crate::allele_likelihoods::GenotypingLikelihoods,
    readsBySample: &[&[GlobalRef]],
    target: &SimpleInterval,
    predicate: ReadPredicate,
) -> HtsResult<()> {
    let contig = env.new_string(target.getContig())?;
    let contig = env.auto_local(contig);
    let methods = overlapMethods(env, bindings)?;
    likelihoods.retainEvidence(|s, id| {
        let record = readsBySample
            .get(s)
            .and_then(|reads| reads.get(id))
            .ok_or_else(|| {
                Failure(
                    3,
                    format!("Missing SAM record for sample {s} evidence {id}"),
                )
            })?;
        env.with_local_frame(16, |env| {
            let obj = env.new_local_ref(record)?;
            let mut read = ReadData::new(env, methods, obj)?;
            predicate(&mut read, target, &contig)
        })
    })
}

/// Prepare the likelihoods used by annotateContext and the BAM support tags.
/// Per-sample IDs in the filtered batches and the likelihoods must refer to
/// the same SAMRecord pool. A call without contamination reuses the matrix.
#[allow(clippy::too_many_arguments)]
pub fn prepareReadAlleleLikelihoodsForAnnotation<'a>(
    env: &mut JNIEnv,
    haplotypes: &[SharedHaplotype],
    perSampleFilteredReadList: &[SampleEvidenceBatch],
    emitReferenceConfidence: bool,
    alleleMapper: &AlleleMapper,
    readAlleleLikelihoodsForGenotyping: crate::allele_likelihoods::GenotypingLikelihoods<'a>,
    call: &JObject,
    relevantReadsOverlap: &SimpleInterval,
    samples: &dyn crate::sample_list::SampleList,
    readsBySample: &[&[GlobalRef]],
    useFilteredReadMapForAnnotations: bool,
    sampleContaminationPresent: bool,
) -> HtsResult<crate::allele_likelihoods::GenotypingLikelihoods<'a>> {
    prepareReadAlleleLikelihoodsForAnnotationWithMethods(
        &mut None,
        env,
        haplotypes,
        perSampleFilteredReadList,
        emitReferenceConfidence,
        alleleMapper,
        readAlleleLikelihoodsForGenotyping,
        call,
        relevantReadsOverlap,
        samples,
        readsBySample,
        useFilteredReadMapForAnnotations,
        sampleContaminationPresent,
    )
}

#[allow(clippy::too_many_arguments)]
fn prepareReadAlleleLikelihoodsForAnnotationWithMethods<'a>(
    bindings: &mut Option<Methods>,
    env: &mut JNIEnv,
    haplotypes: &[SharedHaplotype],
    perSampleFilteredReadList: &[SampleEvidenceBatch],
    emitReferenceConfidence: bool,
    alleleMapper: &AlleleMapper,
    readAlleleLikelihoodsForGenotyping: crate::allele_likelihoods::GenotypingLikelihoods<'a>,
    call: &JObject,
    relevantReadsOverlap: &SimpleInterval,
    samples: &dyn crate::sample_list::SampleList,
    readsBySample: &[&[GlobalRef]],
    useFilteredReadMapForAnnotations: bool,
    sampleContaminationPresent: bool,
) -> HtsResult<crate::allele_likelihoods::GenotypingLikelihoods<'a>> {
    let mut result = if useFilteredReadMapForAnnotations || !sampleContaminationPresent {
        readAlleleLikelihoodsForGenotyping
    } else {
        let mut projected = readAlleleLikelihoodsForGenotyping
            .remarginalizeForAnnotation(env, haplotypes, alleleMapper)?;
        // This branch uses relevantReadsOverlap::overlaps even under BQD/FRD,
        // and does not set the variant-calling subset on the new projection.
        retainOverlappingEvidence(
            bindings,
            env,
            &mut projected,
            readsBySample,
            relevantReadsOverlap,
            composeReadQualifiesForGenotypingPredicate(false, false),
        )?;
        if emitReferenceConfidence {
            let nonref = crate::reference_confidence_utils::nonRefAllele(env)?;
            let nonref = env.auto_local(nonref);
            projected.addNonReferenceAllele(env, &nonref)?;
        }
        projected
    };
    let alleles = invoke!(env, call, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let alleles = env.auto_local(alleles);
    if invoke!(env, &*alleles, "size", "()I", &[])?.i()? as usize != result.alleles.len() {
        result.updateNonRefAlleleLikelihoodsForAlleles(env, Some(&alleles))?;
    }
    let overlap = overlappingFilteredReadsWithMethods(
        bindings, env, perSampleFilteredReadList, relevantReadsOverlap,
    )?;
    result.addEvidence(env, samples, &overlap, 0.0)?;
    Ok(result)
}

/// Construct the no-call list once per assignGenotypeLikelihoods traversal.
pub fn noCallAlleles<'j>(env: &mut JNIEnv<'j>, ploidy: i32) -> HtsResult<JObject<'j>> {
    Ok(crate::gatk_variant_context_utils::germline::noCallAlleles(
        env, ploidy,
    )?)
}

/// HC computes the raw likelihoods in the order of the input matrix when
/// allele counts match. Only a different count selects a new indexed list.
#[allow(clippy::too_many_arguments)]
pub fn calculateGLsForThisEvent<'j, M: crate::genotyping_model::GenotypingModel>(
    env: &mut JNIEnv<'j>,
    genotypingModel: &M,
    data: &crate::genotyping_data::GenotypingData,
    mergedVC: &JObject,
    noCallAlleles: &JObject,
    paddedReference: &[u8],
    offsetForRefIntoEvent: i32,
    dragstrs: Option<&M::DragstrReferenceAnalyzer>,
) -> HtsResult<JObject<'j>> {
    use crate::{
        allele_list::{invalid, AlleleList},
        genotyping_data::sampleError,
        sample_list::SampleList,
    };
    if mergedVC.is_null() {
        return Err(invalid("mergedVC"));
    }
    env.with_local_frame_returning_local(16, |env| {
        let vcAlleles = invoke!(env, mergedVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let target;
        let alleleList =
            if data.numberOfAlleles() == invoke!(env, &vcAlleles, "size", "()I", &[])?.i()? {
                data.asListOfAlleles()
            } else {
                target = crate::allele_list::newList(env, &vcAlleles)?;
                target.asListOfAlleles()
            };
        let likelihoods = genotypingModel.calculateLikelihoods(
            env,
            alleleList,
            data,
            paddedReference,
            offsetForRefIntoEvent,
            dragstrs,
        )?;
        let sampleCount = data.numberOfSamples();
        let result = env
            .call_static_method(
                "htsjdk/variant/variantcontext/GenotypesContext",
                "create",
                "(I)Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[sampleCount.into()],
            )?
            .l()?;
        for s in 0..sampleCount {
            env.with_local_frame(12, |env| -> HtsResult<()> {
                let units = data.getSample(s).map_err(sampleError)?;
                let chars = env.new_char_array(units.len() as i32)?;
                env.set_char_array_region(&chars, 0, units)?;
                let name = env.new_object("java/lang/String", "([C)V", &[(&chars).into()])?;
                let builder = env.new_object(
                    "htsjdk/variant/variantcontext/GenotypeBuilder",
                    "(Ljava/lang/String;)V",
                    &[(&name).into()],
                )?;
                let builder = invoke!(
                    env,
                    &builder,
                    "alleles",
                    "(Ljava/util/List;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[noCallAlleles.into()]
                )?
                .l()?;
                let pls = invoke!(
                    env,
                    likelihoods.sampleLikelihoods(s)?.as_obj(),
                    "getAsPLs",
                    "()[I",
                    &[]
                )?
                .l()?;
                let builder = invoke!(
                    env,
                    &builder,
                    "PL",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[(&pls).into()]
                )?
                .l()?;
                let g = invoke!(
                    env,
                    &builder,
                    "make",
                    "()Lhtsjdk/variant/variantcontext/Genotype;",
                    &[]
                )?
                .l()?;
                invoke!(
                    env,
                    &result,
                    "add",
                    "(Lhtsjdk/variant/variantcontext/Genotype;)Z",
                    &[(&g).into()]
                )?;
                Ok(())
            })?;
        }
        Ok(result)
    })
}

use crate::{
    dragstr_params::DragstrParams, dragstr_reference_analyzer::DragstrReferenceAnalyzer,
    genotype_prior_calculator::GenotypePriorCalculator, natural_log_utils::unary,
};
use std::collections::BTreeSet;

fn isDragstrSTRAnalyzerNecessary(
    env: &mut JNIEnv,
    starts: &BTreeSet<i32>,
    haplotypes: &[SharedHaplotype],
    params: Option<&DragstrParams>,
    dontUseDragstrPriors: bool,
) -> HtsResult<bool> {
    if starts.is_empty() || params.is_none() || dontUseDragstrPriors {
        return Ok(false);
    }
    for h in haplotypes {
        let h = h.borrow();
        let map = h
            .getEventMap()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        for event in map.getEvents() {
            // containsInlineIndel excludes the HTSJDK spanning deletion singleton.
            if event.isIndel(env)? {
                let span = env
                    .get_static_field(
                        "htsjdk/variant/variantcontext/Allele",
                        "SPAN_DEL",
                        "Lhtsjdk/variant/variantcontext/Allele;",
                    )?
                    .l()?;
                let span = env.auto_local(span);
                if !env.is_same_object(event.altAllele(), &span)? {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

pub fn constructDragstrReferenceSTRAnalyzerIfNecessary<'a>(
    env: &mut JNIEnv,
    haplotypes: &[SharedHaplotype],
    reference: &'a [u8],
    refLoc: &SimpleInterval,
    starts: &BTreeSet<i32>,
    params: Option<&DragstrParams>,
    dontUseDragstrPriors: bool,
) -> HtsResult<Option<DragstrReferenceAnalyzer<'a>>> {
    if !isDragstrSTRAnalyzerNecessary(env, starts, haplotypes, params, dontUseDragstrPriors)? {
        return Ok(None);
    }
    let offset = starts.first().unwrap() - refLoc.getStart();
    // Include the base immediately after the last event.
    let to = starts.last().unwrap() - refLoc.getStart() + 2;
    DragstrReferenceAnalyzer::of(reference, offset, to, params.unwrap().maximumPeriod()).map(Some)
}

/// pos is the zero-based reference offset immediately after the event start.
pub fn resolveGenotypePriorCalculator(
    env: &mut JNIEnv,
    strs: Option<&DragstrReferenceAnalyzer>,
    pos: i32,
    args: &GenotypeCalculationArgumentCollection,
    params: Option<&DragstrParams>,
    dragstrHetHomRatio: i32,
) -> HtsResult<GenotypePriorCalculator> {
    let Some(params) = params.filter(|_| !args.dontUseDragstrPriors) else {
        return GenotypePriorCalculator::assumingHWFromArgs(env, args);
    };
    let snp = args
        .snpHeterozygosity
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    let ratio = f64::from(dragstrHetHomRatio);
    if let Some(strs) = strs {
        let period = strs.period(pos)?;
        let repeats = strs.repeatLength(pos)?;
        let logSnp = unary(env, "log10", snp)?;
        GenotypePriorCalculator::givenDragstrParams(env, params, period, repeats, logSnp, ratio)
    } else {
        let logSnp = unary(env, "log10", snp)?;
        let indel = args.indelHeterozygosity;
        let logIndel = unary(env, "log10", indel)?;
        let smaller = env
            .call_static_method(
                "java/lang/Math",
                "min",
                "(DD)D",
                &[snp.into(), indel.into()],
            )?
            .d()?;
        let other = unary(env, "log10", smaller)?;
        GenotypePriorCalculator::givenHetToHomRatio(env, logSnp, logIndel, other, ratio)
    }
}

/// The DRAGstr step of assignGenotypeLikelihoods uses the annotated, possibly
/// trimmed alleles. The STR position is relative to the untrimmed event.
pub fn annotateDragstrForEvent<'j>(
    env: &mut JNIEnv<'j>,
    annotatedCall: JObject<'j>,
    dragstrs: Option<&DragstrReferenceAnalyzer>,
    dragstrParams: Option<&DragstrParams>,
    strOffset: i32,
) -> HtsResult<JObject<'j>> {
    let Some(strs) = dragstrs else {
        return Ok(annotatedCall);
    };
    if !crate::gatk_variant_context_utils::containsInlineIndel(env, &annotatedCall)? {
        return Ok(annotatedCall);
    }
    let period = strs.period(strOffset)?;
    let repeats = strs.repeatLength(strOffset)?;
    let params =
        dragstrParams.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    crate::dragstr_variant_context_annotations::annotateVariantContextWithDragstrParametersUsed(
        env,
        &annotatedCall,
        params,
        period,
        repeats,
    )
}

use crate::{
    allele_likelihoods::{GenotypingLikelihoods, SampleLikelihoods},
    likelihood_matrix::LikelihoodMatrix,
    per_allele_annotation::{Likelihoods, Read, Sample, Variant},
    strand_bias_test::{SampleStrands, StrandBiasTest},
    variant_annotator_engine::{
        AnnotationCalls, InfoMode, LikelihoodInputs, ReadLikelihoods, VariantAnnotatorEngine,
    },
};

/// The read indices address the same SAMRecord pools used by
/// prepareReadAlleleLikelihoodsForAnnotation. Only the active prefix of
/// each likelihood row corresponds to the current evidence.
pub struct ReadAnnotationSample<'a> {
    pub evidence: &'a [usize],
    pub values: &'a [Vec<f64>],
}

pub struct ReadAnnotationInput<'a> {
    pub alleles: &'a [GlobalRef],
    pub naturalLog: bool,
    pub samples: Vec<ReadAnnotationSample<'a>>,
}

impl<'a> From<&'a GenotypingLikelihoods<'_>> for ReadAnnotationInput<'a> {
    fn from(l: &'a GenotypingLikelihoods) -> Self {
        Self {
            alleles: &l.alleles,
            naturalLog: l.isNaturalLog,
            samples: l
                .samples
                .iter()
                .map(|s| ReadAnnotationSample {
                    evidence: s.sampleEvidence(),
                    values: s.valuesByAllele(),
                })
                .collect(),
        }
    }
}

use crate::haplotype_filtering_annotation::HaplotypeFilteringAnnotation;

struct ReadAnnotations<'a, 'j> {
    sampleEvidence: &'a [Sample<'a>],
    strands: &'a [SampleStrands<'a, 'j>],
    input: &'a ReadAnnotationInput<'a>,
    readsBySample: &'a [&'a [GlobalRef]],
    reference: Option<usize>,
    interval: Option<&'a SimpleInterval>,
    originalAlignment: &'a crate::original_alignment::OriginalAlignment,
    preFiltering: Option<HaplotypeFilteringAnnotation>,
}

fn unsupportedAnnotation(name: &str) -> Failure {
    Failure(
        3,
        format!("Unsupported HaplotypeCaller read annotation: {name}"),
    )
}

impl<'a, 'j> ReadAnnotations<'a, 'j> {
    fn sample(&self, env: &mut JNIEnv, gt: &JObject) -> HtsResult<&SampleStrands<'a, 'j>> {
        let name = text(env, gt, "getSampleName")?;
        self.strands
            .iter()
            .find(|s| s.likelihoods.sample == name)
            .ok_or_else(|| Failure(3, format!("Missing sample likelihoods for {name}")))
    }
}

impl<'j> AnnotationCalls<'j> for ReadAnnotations<'_, '_> {
    fn addAnnot(&mut self, _: &mut JNIEnv<'j>, _: &'static str) -> HtsResult<bool> {
        Ok(true)
    }
    fn annotateGenotype(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        gt: &JObject,
        builder: &JObject,
        _: bool,
    ) -> HtsResult<()> {
        let sample = self.sample(env, gt)?;
        match name {
            "DepthPerAlleleBySample" => crate::depth_per_allele_by_sample::annotateSample(
                env,
                vc,
                gt,
                builder,
                Some(&sample.likelihoods),
            ),
            "DepthPerSampleHC" => crate::depth_per_sample_hc::annotate(
                env,
                vc,
                gt,
                builder,
                Some(&sample.likelihoods),
            ),
            "StrandBiasBySample" => {
                crate::strand_bias_by_sample::annotate(env, vc, gt, builder, Some(sample))
            }
            _ => Err(unsupportedAnnotation(name)),
        }
    }
    fn annotateInfo(
        &mut self,
        env: &mut JNIEnv<'j>,
        name: &'static str,
        vc: &JObject,
        mode: InfoMode,
    ) -> HtsResult<JObject<'j>> {
        match (mode, name) {
            (InfoMode::Jumbo { useFragmentHaplotypes: false }, "HaplotypeFilteringAnnotation") => {
                Ok(self.preFiltering.ok_or_else(|| unsupportedAnnotation(name))?.annotate(env)?)
            }
            (InfoMode::Standard, "CountNs") => {
                let reads = crate::count_ns::Evidence {
                    samples: self.sampleEvidence,
                    // Validated when constructing the annotation read views.
                    record: &|s, i| &self.readsBySample[s][self.input.samples[s].evidence[i]],
                };
                crate::count_ns::annotate(env, vc, Some(&reads))
            }
            (InfoMode::Standard, "OriginalAlignment") => {
                let reads = crate::original_alignment::Evidence {
                    input: self.input,
                    strands: self.strands,
                    readsBySample: self.readsBySample,
                    reference: self.reference,
                };
                self.originalAlignment.annotate(env, vc, self.interval, Some(&reads))
            }
            (InfoMode::Standard, "FisherStrand") => {
                StrandBiasTest::FisherStrand.annotateWithLikelihoods(env, vc, Some(self.strands))
            }
            (InfoMode::Standard, "StrandOddsRatio") => {
                StrandBiasTest::StrandOddsRatio.annotateWithLikelihoods(env, vc, Some(self.strands))
            }
            (InfoMode::Standard, "QualByDepth") => {
                crate::qual_by_depth::germline::annotateWithEvidence(env, vc, |env, gt| {
                    Ok(Some(
                        self.sample(env, gt)?.likelihoods.matrix.evidenceCount(),
                    ))
                })
            }
            (InfoMode::Standard, "ChromosomeCounts") => {
                Ok(crate::chromosome_counts::annotate(env, vc)?)
            }
            _ => Err(unsupportedAnnotation(name)),
        }
    }
}

struct AnnotationRead {
    start: i32,
    end: i32,
    length: i32,
    fragment_length: i32,
    mapping_quality: i32,
    cigar: Vec<crate::cigar_utils::CigarElement>,
    qualities: Vec<i8>,
}

impl AnnotationRead {
    fn asRead(&self) -> Read<'_> {
        Read {
            start: self.start,
            end: self.end,
            length: self.length,
            fragment_length: self.fragment_length,
            mapping_quality: self.mapping_quality,
            cigar: &self.cigar,
            qualities: &self.qualities,
        }
    }
    fn fromRecord(
        env: &mut JNIEnv,
        methods: &Methods,
        record: &GlobalRef,
    ) -> HtsResult<(Self, bool)> {
        env.with_local_frame(16, |env| {
            let obj = env.new_local_ref(record)?;
            let mut read = ReadData::new(env, methods, obj)?;
            let cigar = read.getCigarElementsWith(|op, len| {
                crate::cigar_utils::operation(if op == "EQ" { b'=' } else { op.as_bytes()[0] }, len)
            })?;
            let qualities = read
                .getBaseQualitiesNoCopy()?
                .into_iter()
                .map(|b| b as i8)
                .collect();
            Ok((
                Self {
                    start: read.getStart()?,
                    end: read.getEnd()?,
                    length: read.getLength()? as i32,
                    fragment_length: read.getFragmentLength()?,
                    mapping_quality: read.mappingQualityValue()?,
                    cigar,
                    qualities,
                },
                read.flags() & 0x10 != 0,
            ))
        })
    }
}

/// Read-backed callback for makeAnnotatedCall, before reverse trimming.
/// The sample list and SAMRecord pools follow likelihood sample order;
/// genotype and VC allele order may differ from the matrix axes.
pub fn annotateContext<'j, 'a>(
    env: &mut JNIEnv<'j>,
    call: &JObject,
    engine: &VariantAnnotatorEngine,
    likelihoods: impl Into<ReadAnnotationInput<'a>>,
    samples: &dyn crate::sample_list::SampleList,
    readsBySample: &[&[GlobalRef]],
    rankSum: &crate::mann_whitney_u::MannWhitneyU,
) -> HtsResult<JObject<'j>> {
    annotateContextWithHaplotypes(env, call, engine, likelihoods, samples, readsBySample, rankSum, None, None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn annotateContextWithHaplotypes<'j, 'a>(
    env: &mut JNIEnv<'j>,
    call: &JObject,
    engine: &VariantAnnotatorEngine,
    likelihoods: impl Into<ReadAnnotationInput<'a>>,
    samples: &dyn crate::sample_list::SampleList,
    readsBySample: &[&[GlobalRef]],
    rankSum: &crate::mann_whitney_u::MannWhitneyU,
    preFiltering: Option<HaplotypeFilteringAnnotation>,
    interval: Option<&SimpleInterval>,
) -> HtsResult<JObject<'j>> {
    if engine.noReadLikelihoods {
        return Err(Failure(
            3,
            "Expected a read-backed annotation engine".into(),
        ));
    }
    if let Some(name) = engine
        .getJumboInfoAnnotations()
        .filter(|name| *name != "HaplotypeFilteringAnnotation" || preFiltering.is_none())
        .chain(engine.getJumboGenotypeAnnotations())
        .next()
    {
        return Err(unsupportedAnnotation(name));
    }
    for name in engine.getGenotypeAnnotations() {
        if !matches!(
            name,
            "DepthPerAlleleBySample" | "DepthPerSampleHC" | "StrandBiasBySample"
        ) {
            return Err(unsupportedAnnotation(name));
        }
    }
    let input = likelihoods.into();
    if input.samples.len() != samples.numberOfSamples() as usize
        || readsBySample.len() != input.samples.len()
    {
        return Err(Failure(
            3,
            "Sample count differs from read likelihoods".into(),
        ));
    }
    let alleles = env.new_object(
        "java/util/ArrayList",
        "(I)V",
        &[(input.alleles.len() as i32).into()],
    )?;
    let alleles = env.auto_local(alleles);
    let mut reference = None;
    for (i, a) in input.alleles.iter().enumerate() {
        if invoke!(env, a.as_obj(), "isReference", "()Z", &[])?.z()? {
            reference = Some(i);
        }
        invoke!(
            env,
            &alleles,
            "add",
            "(Ljava/lang/Object;)Z",
            &[a.as_obj().into()]
        )?;
    }
    let vcAlleles = invoke!(env, call, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let vcAlleles = env.auto_local(vcAlleles);
    let mut allele_rows = Vec::new();
    for i in 0..invoke!(env, &vcAlleles, "size", "()I", &[])?.i()? {
        let a = invoke!(env, &vcAlleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let a = env.auto_local(a);
        let row = invoke!(
            env,
            &alleles,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&*a).into()]
        )?
        .i()?;
        allele_rows.push(
            usize::try_from(row)
                .map_err(|_| Failure(3, "VC allele missing from read likelihoods".into()))?,
        );
    }
    let variant = Variant {
        start: invoke!(env, call, "getStart", "()I", &[])?.i()?,
        end: invoke!(env, call, "getEnd", "()I", &[])?.i()?,
        allele_rows: &allele_rows,
    };
    let methods = Methods::new(env)?;
    let mut names = Vec::new();
    let mut records = Vec::new();
    let mut reverse = Vec::new();
    let mut rows = Vec::new();
    for (s, (sample, pool)) in input.samples.iter().zip(readsBySample).enumerate() {
        let name = samples
            .getSample(s as i32)
            .map_err(|e| Failure(3, format!("{e:?}")))?;
        names.push(String::from_utf16(name).map_err(|e| Failure(3, e.to_string()))?);
        if sample.values.len() != input.alleles.len() {
            return Err(Failure(
                3,
                "Allele count differs from read likelihoods".into(),
            ));
        }
        let active = sample.evidence.len();
        rows.push(
            sample
                .values
                .iter()
                .map(|r| {
                    r.get(..active).ok_or_else(|| {
                        Failure(3, "Read likelihood row shorter than active evidence".into())
                    })
                })
                .collect::<HtsResult<Vec<_>>>()?,
        );
        let mut reads = Vec::with_capacity(active);
        let mut strands = Vec::with_capacity(active);
        for &id in sample.evidence {
            let rec = pool.get(id).ok_or_else(|| {
                Failure(
                    3,
                    format!("Missing SAM record for sample {s} evidence {id}"),
                )
            })?;
            let (read, strand) = AnnotationRead::fromRecord(env, &methods, rec)?;
            reads.push(read);
            strands.push(strand);
        }
        records.push(reads);
        reverse.push(strands);
    }
    let evidence: Vec<Vec<_>> = records
        .iter()
        .map(|rs| rs.iter().map(AnnotationRead::asRead).collect())
        .collect();
    let mut strands = Vec::new();
    let mut perSample = Vec::new();
    for (s, row) in rows.iter().enumerate() {
        let matrix = LikelihoodMatrix::new(row, evidence[s].len() as i32)?;
        strands.push(SampleStrands {
            likelihoods: SampleLikelihoods {
                sample: &names[s],
                alleles: &alleles,
                matrix,
                natural_log: input.naturalLog,
            },
            reverse: &reverse[s],
        });
        perSample.push(Sample {
            likelihoods: matrix,
            evidence: &evidence[s],
        });
    }
    let view = ReadLikelihoods {
        variant: &variant,
        likelihoods: &Likelihoods {
            allele_count: input.alleles.len(),
            reference,
            natural_log: input.naturalLog,
            samples: &perSample,
        },
        isReverse: &|s, i| reverse[s][i],
        rankSum,
    };
    engine.annotateContextWithReadLikelihoods(
        env,
        call,
        LikelihoodInputs {
            readHaplotypeAlleleLikelihoods: preFiltering.is_some(),
            ..Default::default()
        },
        &view,
        &mut ReadAnnotations {
            sampleEvidence: &perSample,
            strands: &strands,
            input: &input,
            readsBySample,
            reference,
            interval,
            originalAlignment: &engine.originalAlignment,
            preFiltering,
        },
    )
}

/// One active region. Read identifiers address their sample's SAMRecord
/// pool, including reads filtered before genotyping.
#[cfg(feature = "jdk-math")]
pub struct GenotypingRegion<'a> {
    pub haplotypes: &'a [SharedHaplotype],
    pub samples: &'a dyn crate::sample_list::SampleList,
    pub readLikelihoods: &'a mut [crate::allele_likelihoods::SampleEvidenceLikelihoods],
    pub readsBySample: &'a [&'a [GlobalRef]],
    pub naturalLog: bool,
    pub perSampleFilteredReadList: &'a [SampleEvidenceBatch<'a>],
    pub reference: &'a [u8],
    pub refLoc: &'a SimpleInterval,
    pub activeRegionWindow: &'a SimpleInterval,
    pub givenAlleles: &'a [crate::haplotype_event::Event],
    pub emitReferenceConfidence: bool,
    pub maxMnpDistance: i32,
    pub header: &'a JObject<'a>,
    pub withBamOut: bool,
    pub suspiciousLocations: &'a BTreeSet<i32>,
}

#[cfg(feature = "jdk-math")]
fn warnDragenContamination(env: &mut JNIEnv) -> HtsResult<()> {
    use std::sync::atomic::{AtomicBool, Ordering};
    static WARNED: AtomicBool = AtomicBool::new(false);
    if !WARNED.swap(true, Ordering::Relaxed) {
        crate::logging_utils::log(
            env,
            "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerGenotypingEngine",
            "warn",
            concat!(
                "\\n=============================================================================",
                "Sample contamination specified with FRD/BQD enabled. Contamination calling with either BQD or FRD genotyping models enabled is currently unsupported and may produce unexpected results. Use at your own risk.",
                "\n=============================================================================",
            ),
        )?;
    }
    Ok(())
}

#[cfg(feature = "jdk-math")]
pub struct GenotypingOptions<'a> {
    pub applyBQD: bool,
    pub applyFRD: bool,
    pub maxEffectiveDepthAdjustment: i32,
    pub debugAssembly: bool,
    pub disableSpanningEventGenotyping: bool,
    pub informativeReadOverlapMargin: i32,
    pub useFilteredReadMapForAnnotations: bool,
    pub doPhysicalPhasing: bool,
    pub dragstrParams: Option<&'a DragstrParams>,
    pub dragstrHetHomRatio: i32,
}

#[cfg(feature = "jdk-math")]
impl HaplotypeCallerGenotypingEngine {
    /// Per-event genotyping. The annotation callback captures the
    /// feature tracker and any pre-filtering likelihoods for this region.
    pub fn assignGenotypeLikelihoods(
        &mut self,
        env: &mut JNIEnv,
        configuration: &mut StandardCallerArgumentCollection,
        genotypingModel: &crate::independent_sample_genotypes_model::IndependentSampleGenotypesModel<'_, '_>,
        options: &GenotypingOptions,
        region: GenotypingRegion,
        mut annotateContext: impl for<'j> FnMut(
            &mut JNIEnv<'j>,
            &JObject,
            &mut ReferenceContext<'_, 'j>,
            &GenotypingLikelihoods<'_>,
        ) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<CalledHaplotypes> {
        use crate::{
            allele_likelihoods::marginalizeForGenotyping,
            allele_list::invalid,
            assembly_based_caller_utils as assembly,
            genotyping_data::{sampleError, GenotypingData},
            haplotype_event_map::EventMap,
            homogeneous_ploidy_model::HomogeneousPloidyModel,
        };
        let GenotypingRegion {
            haplotypes,
            samples,
            readLikelihoods,
            readsBySample,
            naturalLog,
            perSampleFilteredReadList,
            reference,
            refLoc,
            activeRegionWindow,
            givenAlleles,
            emitReferenceConfidence,
            maxMnpDistance,
            header,
            withBamOut,
            suspiciousLocations,
        } = region;
        if haplotypes.is_empty() {
            return Err(invalid("haplotypes input should be non-empty and non-null"));
        }
        if samples.numberOfSamples() <= 0 {
            return Err(invalid(
                "readLikelihoods input should be non-empty and non-null",
            ));
        }
        if readLikelihoods.len() != samples.numberOfSamples() as usize
            || readsBySample.len() != readLikelihoods.len()
        {
            return Err(invalid(
                "Expected a likelihood matrix and read pool per sample",
            ));
        }
        if reference.is_empty() {
            return Err(invalid("ref bytes input should be non-empty and non-null"));
        }
        if refLoc.size() as usize != reference.len() {
            return Err(invalid(" refLoc length must match ref bytes"));
        }
        if !refLoc.contains(Some(activeRegionWindow)) {
            return Err(invalid("refLoc must contain activeRegionWindow"));
        }
        if maxMnpDistance < 0 {
            return Err(invalid("maxMnpDistance may not be negative."));
        }
        EventMap::buildEventMapsForHaplotypes(
            env,
            haplotypes.iter().map(|h| h.borrow_mut()),
            reference,
            refLoc,
            options.debugAssembly,
            maxMnpDistance,
        )?;
        let eventStarts =
            EventMap::getEventStartPositionsFrom(haplotypes.iter().map(|h| h.borrow()))?;
        let mut calls = GenotypingCalls::new(env)?;
        let ploidy = configuration.genotypeArgs.samplePloidy;
        let model = HomogeneousPloidyModel::new(Some(samples), ploidy).map_err(sampleError)?;
        let noCalls = noCallAlleles(env, ploidy)?;
        let noCalls = env.auto_local(noCalls);
        if withBamOut {
            assembly::annotateGenotypingRegion(
                env,
                haplotypes,
                readLikelihoods,
                readsBySample,
                naturalLog,
                activeRegionWindow,
            )?;
        }
        let dragstrs = constructDragstrReferenceSTRAnalyzerIfNecessary(
            env,
            haplotypes,
            reference,
            refLoc,
            &eventStarts,
            options.dragstrParams,
            configuration.genotypeArgs.dontUseDragstrPriors,
        )?;
        let includeSpanning = !options.disableSpanningEventGenotyping;
        let mut annotationReference: Option<GlobalRef> = None;
        let mut overlapBindings = None;
        for &loc in eventStarts.range(activeRegionWindow.getStart()..=activeRegionWindow.getEnd()) {
            env.with_local_frame(192, |env| -> HtsResult<()> {
                let events = assembly::getVariantsFromActiveHaplotypes(
                    env,
                    loc,
                    haplotypes,
                    includeSpanning,
                )?;
                let offset = loc - refLoc.getStart();
                let refAllele = env
                    .call_static_method(
                        "htsjdk/variant/variantcontext/Allele",
                        "create",
                        "(BZ)Lhtsjdk/variant/variantcontext/Allele;",
                        &[(reference[offset as usize] as i8).into(), true.into()],
                    )?
                    .l()?;
                let events = replaceSpanDels(env, &events, &refAllele, loc)?;
                let merged = assembly::makeMergedVariantContext(env, &events)?;
                if merged.is_null() {
                    return Ok(());
                }
                let mut alleleCount = invoke!(env, &merged, "getNAlleles", "()I", &[])?.i()?;
                let mut mapper =
                    assembly::createAlleleMapper(env, &merged, loc, haplotypes, includeSpanning)?;
                let mut vc = removeAltAllelesIfTooManyGenotypes(
                    env,
                    ploidy,
                    &mut mapper,
                    &merged,
                    configuration.genotypeArgs.maxGenotypeCount,
                    &mut self.practicalAlleleCountForPloidy,
                )?;
                let mut read = marginalizeForGenotyping(
                    env,
                    haplotypes,
                    readLikelihoods,
                    &mapper,
                    naturalLog,
                )?;
                let dictionary = invoke!(
                    env,
                    header,
                    "getSequenceDictionary",
                    "()Lhtsjdk/samtools/SAMSequenceDictionary;",
                    &[]
                )?
                .l()?;
                retainEvidenceForGenotypingWithMethods(
                    &mut overlapBindings,
                    env,
                    &vc,
                    &dictionary,
                    options.informativeReadOverlapMargin,
                    options.applyBQD,
                    options.applyFRD,
                    &mut read,
                    readsBySample,
                )?;
                let contamination = configuration.isSampleContaminationPresent();
                let useDragenModel = options.applyBQD || options.applyFRD;
                if contamination {
                    if useDragenModel {
                        warnDragenContamination(env)?;
                    }
                    let map = configuration.getSampleContamination(env)?;
                    read.contaminationDownsampling(env, samples, &map, readsBySample)?;
                }
                if emitReferenceConfidence {
                    vc = addNonRefSymbolicAllele(env, &vc, &mut read, &mut alleleCount)?;
                }
                let data = GenotypingData::new(&model, samples, &read)?;
                let genotypes = if useDragenModel {
                    // The model observes this event's retained and HMM-filtered evidence.
                    // Its sample-local column indices differ from SAMRecord pool indices.
                    let dragen = crate::dragen_genotypes_model::DRAGENGenotypesModel::new(
                        genotypingModel.math,
                        options.applyBQD,
                        options.applyFRD,
                        options.informativeReadOverlapMargin,
                        options.maxEffectiveDepthAdjustment,
                        options.dragstrParams,
                        &read,
                        readsBySample,
                    )?;
                    calculateGLsForThisEvent(
                        env, &dragen, &data, &vc, &noCalls, reference, offset, dragstrs.as_ref(),
                    )?
                } else {
                    calculateGLsForThisEvent(
                        env, genotypingModel, &data, &vc, &noCalls, reference, offset, None,
                    )?
                };
                let gpc = resolveGenotypePriorCalculator(
                    env,
                    dragstrs.as_ref(),
                    offset + 1,
                    &configuration.genotypeArgs,
                    options.dragstrParams,
                    options.dragstrHetHomRatio,
                )?;
                let call = self.calculateGenotypesForEventWithPriors(
                    env,
                    &vc,
                    &genotypes,
                    Some(&gpc),
                    givenAlleles,
                )?;
                if call.is_null() {
                    return Ok(());
                }
                let overlap = read
                    .getVariantCallingSubsetApplied()
                    .ok_or_else(|| invalid("Missing variant calling interval"))?
                    .clone();
                let prepared = prepareReadAlleleLikelihoodsForAnnotationWithMethods(
                    &mut overlapBindings,
                    env,
                    haplotypes,
                    perSampleFilteredReadList,
                    emitReferenceConfidence,
                    &mapper,
                    read,
                    &call,
                    &overlap,
                    samples,
                    readsBySample,
                    options.useFilteredReadMapForAnnotations,
                    contamination,
                )?;
                // Keep a single reference array across local frames, created on the first call.
                let bases = match annotationReference.as_ref() {
                    Some(bases) => bases,
                    None => {
                        let array = env.byte_array_from_slice(reference)?;
                        annotationReference.insert(env.new_global_ref(array)?)
                    }
                };
                let annotated = makeAnnotatedCall(
                    env,
                    bases.as_obj().into(),
                    refLoc,
                    header,
                    &vc,
                    alleleCount,
                    &call,
                    |env, call, context| annotateContext(env, call, context, &prepared),
                )?;
                if suspiciousLocations.contains(&loc) {
                    let info = invoke!(
                        env,
                        &annotated,
                        "getCommonInfo",
                        "()Lhtsjdk/variant/variantcontext/CommonInfo;",
                        &[]
                    )?
                    .l()?;
                    let key = crate::annotation_values::string_key(
                        env,
                        crate::gatk_vcf_constants::POSSIBLE_FP_ADJACENT_TP_KEY,
                    )?;
                    let value = env
                        .get_static_field("java/lang/Boolean", "TRUE", "Ljava/lang/Boolean;")?
                        .l()?;
                    invoke!(
                        env,
                        &info,
                        "putAttribute",
                        "(Ljava/lang/String;Ljava/lang/Object;)V",
                        &[(&key).into(), (&value).into()]
                    )?;
                }
                let annotated = annotateDragstrForEvent(
                    env,
                    annotated,
                    dragstrs.as_ref(),
                    options.dragstrParams,
                    offset + 1,
                )?;
                calls.addCall(env, &call, &annotated, &mapper, withBamOut, |env, call| {
                    assembly::annotateGenotypingSupport(env, call, &prepared, readsBySample)
                })
            })?;
        }
        calls.finish(env, options.doPhysicalPhasing, assembly::phaseCalls)
    }
}
