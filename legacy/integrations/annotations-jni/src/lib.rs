//! JNI boundaries for the GATK INFO annotations implemented in Rust.
use jni::{
    errors::Result,
    objects::{JClass, JObject, JObjectArray},
    sys::jobject,
    JNIEnv,
};
use std::panic::{catch_unwind, AssertUnwindSafe};

mod data;
mod mann_whitney;
mod get_pileup_summaries;
mod pileup_counts;
mod contamination_filter;
mod select_variants;
mod fisher;
mod inbreeding;
mod dirichlet;
mod frdbqd;

fn boundary<'j, R>(
    mut env: JNIEnv<'j>,
    fallback: R,
    call: impl FnOnce(&mut JNIEnv<'j>) -> Result<R>,
) -> R {
    let error = match catch_unwind(AssertUnwindSafe(|| call(&mut env))) {
        Ok(Ok(value)) => return value,
        Ok(Err(error)) => error.to_string(),
        Err(_) => "Rust annotation panicked".to_owned(),
    };
    if matches!(env.exception_check(), Ok(false)) {
        let _ = env.throw_new("java/lang/IllegalStateException", error);
    }
    fallback
}

fn object_result<'j>(
    env: JNIEnv<'j>,
    call: impl FnOnce(&mut JNIEnv<'j>) -> Result<JObject<'j>>,
) -> jobject {
    boundary(env, std::ptr::null_mut(), |env| {
        call(env).map(JObject::into_raw)
    })
}

macro_rules! annotation {
    ($name:ident, $implementation:path) => {
        #[no_mangle]
        pub extern "system" fn $name<'j>(
            env: JNIEnv<'j>,
            _class: JClass,
            _annotation: JObject,
            _reference: JObject,
            variant: JObject<'j>,
            _likelihoods: JObject,
        ) -> jobject {
            object_result(env, |env| $implementation(env, &variant))
        }
    };
}

annotation!(
    Java_org_rugatk_bindings_Annotations_chromosomeCounts,
    gatk_rs::chromosome_counts::annotate
);
annotation!(
    Java_org_rugatk_bindings_Annotations_sampleList,
    gatk_rs::annotation_sample_list::annotate
);
annotation!(
    Java_org_rugatk_bindings_Annotations_genotypeSummaries,
    gatk_rs::genotype_summaries::annotate
);

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_chromosomeCountKeys<
    'j,
>(
    env: JNIEnv<'j>,
    _class: JClass,
    _annotation: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        let class = "org/broadinstitute/hellbender/tools/walkers/annotator/ChromosomeCounts";
        let keys = env
            .get_static_field(class, "keyNames", "[Ljava/lang/String;")?
            .l()?;
        gatk_rs::chromosome_counts::getKeyNames(env, &JObjectArray::from(keys))
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_sampleListKeys(
    env: JNIEnv,
    _class: JClass,
    _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::annotation_sample_list::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_genotypeSummaryKeys(
    env: JNIEnv,
    _class: JClass,
    _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::genotype_summaries::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_rawGtCombine<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    annotation: JObject<'j>,
    _alleles: JObject,
    items: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::raw_gt_count::combineRawData(env, &annotation, &items)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mappingQualityRankSumElement<'j>(
    env: JNIEnv<'j>, _class: JClass, _annotation: JObject, read: JObject<'j>, variant: JObject,
) -> jobject {
    object_result(env, |env| gatk_rs::mapping_quality_rank_sum_test::getElementForRead(env, &read, &variant))
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mappingQualityRankSumKeys<'j>(
    env: JNIEnv<'j>, _class: JClass, _annotation: JObject,
) -> jobject {
    object_result(env, gatk_rs::mapping_quality_rank_sum_test::getKeyNames)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_asDataInit(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::initializeAttributeMap(env, &this)?;
        Ok(JObject::null())
    });
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_asDataRefStatus(
    _env: JNIEnv,
    _class: JClass,
    count: i64,
) -> i32 {
    gatk_rs::allele_specific_annotation_data::checkRefAlleles(count)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_asDataAlleles(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::getAlleles(env, &this)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_asDataRef(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::getRefAllele(env, &this)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_asDataSetMap(
    env: JNIEnv,
    _class: JClass,
    this: JObject,
    map: JObject,
) {
    object_result(env, |env| {
        gatk_rs::allele_specific_annotation_data::setAttributeMap(env, &this, &map)?;
        Ok(JObject::null())
    });
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_calculateContamination<
    'j,
>(
    env: JNIEnv<'j>,
    _class: JClass,
    tool: JObject,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::calculate_contamination::doWork(env, &tool)
    })
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_ContaminationBindings_evaluate(
    env: JNIEnv,
    _class: JClass,
    x: f64,
) -> f64 {
    boundary(
        env,
        0.0,
        |env| match gatk_rs::contamination_model::evaluate(env, x) {
            Ok(v) => Ok(v),
            Err(message) => {
                if !env.exception_check()? {
                    env.throw_new("java/lang/IllegalStateException", message)?;
                }
                Err(jni::errors::Error::JavaException)
            }
        },
    )
}

mod excess_het;

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_strandOddsRatio(
    _env: JNIEnv, _class: JClass, t00: f64, t01: f64, t11: f64, t10: f64,
) -> f64 {
    gatk_rs::strand_odds_ratio::symmetric_ratio(t00, t01, t11, t10)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_strandOddsWithin(
    _env: JNIEnv, _class: JClass, first: f64, second: f64,
) -> f64 {
    gatk_rs::strand_odds_ratio::strand_ratio(first, second)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_coverageHasDepth(
    _env: JNIEnv,
    _class: JClass,
    first_count: i32,
) -> jni::sys::jboolean {
    gatk_rs::coverage::annotate(first_count).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_coverageKeys(
    env: JNIEnv,
    _class: JClass,
    key: JObject,
) -> jobject {
    object_result(env, |env| gatk_rs::coverage::getKeyNames(env, &key))
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_coverageResult(
    env: JNIEnv,
    _class: JClass,
    key: JObject,
    value: JObject,
) -> jobject {
    object_result(env, |env| gatk_rs::coverage::result(env, &key, &value))
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_evidenceCount(
    mut env: JNIEnv,
    _class: JClass,
    by_sample: JObject,
) -> jni::sys::jlong {
    match gatk_rs::allele_likelihoods::evidenceCount(&mut env, &by_sample) {
        Ok(value) => value,
        Err(err) => {
            if !env.exception_check().unwrap_or(true) {
                let _ = env.throw_new("java/lang/IllegalStateException", err.to_string());
            }
            gatk_rs::allele_likelihoods::USE_JDK_STREAM
        }
    }
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_baseQualityKeys<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    key: JObject<'j>,
) -> jobject {
    object_result(env, |env| {
        gatk_rs::base_quality_rank_sum_test::getKeyNames(env, &key)
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_baseQualityValue(
    _env: JNIEnv,
    _class: JClass,
    code: i32,
) -> f64 {
    // All 256 signed Java bytes are valid. The JVM's separate absent tag is
    // below that range, and NaN is outside the range of every byte conversion.
    gatk_rs::base_quality_rank_sum_test::getReadBaseQuality(i8::try_from(code).ok())
        .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_coordinateBefore(
    _env: JNIEnv,
    _class: JClass,
    first: i32,
    second: i32,
) -> jni::sys::jboolean {
    gatk_rs::read_utils::coordinate_before(first, second).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_readIndexAtCoordinate(
    _env: JNIEnv,
    _class: JClass,
    read: i32,
    first: i32,
    last: i32,
    reference: i32,
) -> i64 {
    gatk_rs::read_utils::getReadIndexForReferenceCoordinate(read, first, last, reference)
        .map(i64::from)
        .unwrap_or(i64::MIN)
}

fn pack_bounds((start, end): (i32, i32)) -> i64 {
    (i64::from(start) << 32) | i64::from(end as u32)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_referenceBasesBounds(
    _env: JNIEnv, _class: JClass, variant_start: i32, window_start: i32, length: i32,
) -> i64 {
    pack_bounds(gatk_rs::reference_bases::annotate(variant_start, window_start, length))
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_referenceBasesPadding(
    _env: JNIEnv, _class: JClass, length: i32,
) -> i32 {
    gatk_rs::reference_bases::padding(length)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_referenceBasesMiddle(
    _env: JNIEnv, _class: JClass, length: i32, n: i32,
) -> i64 {
    pack_bounds(gatk_rs::reference_bases::getNMiddleBases(length, n))
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mappingQualityZeroMask(
    _env: JNIEnv,
    _class: JClass,
) -> i32 {
    gatk_rs::mapping_quality_zero::accepted_signs()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mappingQualityZeroEnabled(
    _env: JNIEnv,
    _class: JClass,
    variant: jni::sys::jboolean,
    likelihoods: JObject,
) -> jni::sys::jboolean {
    gatk_rs::mapping_quality_zero::annotate(variant != 0, !likelihoods.is_null()).into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_mappingQualityAggregate(
    _env: JNIEnv,
    _class: JClass,
    empty: jni::sys::jboolean,
) -> i32 {
    gatk_rs::mapping_quality::aggregate(empty != 0).unwrap_or(-1)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_medianValues<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    values: jni::objects::JIntArray<'j>,
) -> jobject {
    object_result(env, |env| {
        let length = env.get_array_length(&values)?;
        let doubles = env.new_double_array(length)?;
        let mut ints = [0; 256];
        let mut converted = [0.0; 256];
        let mut start = 0;
        while start < length {
            let len = (length - start).min(ints.len() as i32) as usize;
            env.get_int_array_region(&values, start, &mut ints[..len])?;
            gatk_rs::math_utils::median_values(&ints[..len], &mut converted[..len]);
            env.set_double_array_region(&doubles, start, &converted[..len])?;
            start += len as i32;
        }
        Ok(doubles.into())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdPhred(
    _env: JNIEnv,
    _class: JClass,
    log10: f64,
) -> f64 {
    gatk_rs::qual_by_depth::phred_qual(log10)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdNormalize(
    _env: JNIEnv,
    _class: JClass,
    qual: f64,
    depth: i32,
) -> f64 {
    gatk_rs::qual_by_depth::annotate(qual, depth)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdNeedsGaussian(
    _env: JNIEnv,
    _class: JClass,
    qd: f64,
) -> jni::sys::jboolean {
    gatk_rs::qual_by_depth::fixTooHighQD(qd).is_none().into()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdJitter(
    _env: JNIEnv,
    _class: JClass,
    gaussian: f64,
) -> f64 {
    gatk_rs::qual_by_depth::fix_with_gaussian(gaussian)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdAlleleDepth(
    _env: JNIEnv,
    _class: JClass,
    total: i32,
    ad_restricted: i32,
    ad: i32,
    reference: i32,
) -> i64 {
    let next = gatk_rs::qual_by_depth::Depth {
        total,
        ad_restricted,
    }
    .with_ad(ad, reference);
    (i64::from(next.ad_restricted) << 32) | i64::from(next.total as u32)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdFallbackDepth(
    _env: JNIEnv,
    _class: JClass,
    total: i32,
    extra: i32,
) -> i32 {
    gatk_rs::qual_by_depth::Depth::with_fallback(total, extra)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_qdDepth(
    _env: JNIEnv,
    _class: JClass,
    total: i32,
    ad_restricted: i32,
) -> i32 {
    gatk_rs::qual_by_depth::Depth {
        total,
        ad_restricted,
    }
    .getDepth()
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_alleleFraction(
    env: JNIEnv,
    _class: JClass,
    values: jni::objects::JDoubleArray,
) -> jni::sys::jboolean {
    boundary(env, 0, |env| {
        // SAFETY: IntStream.mapToDouble(...).toArray() created this private array.
        // Only the suspended caller has a reference, and no element guard exists.
        let mut values = unsafe {
            env.get_array_elements(&values, jni::objects::ReleaseMode::CopyBack)?
        };
        Ok(gatk_rs::allele_fraction::annotate(&mut values).into())
    })
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_adCountInformative(
    _env: JNIEnv,
    _class: JClass,
    previous: i32,
) -> i32 {
    gatk_rs::depth_per_allele_by_sample::countInformativeAllele(previous)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_adAlternateSlot(
    _env: JNIEnv,
    _class: JClass,
    alternate_index: i32,
    allele_count: i32,
) -> i32 {
    gatk_rs::depth_per_allele_by_sample::alternateSlot(alternate_index, allele_count)
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_flushDiploidCounts(
    env:JNIEnv, _class:JClass, buffer:jni::objects::JDoubleArray,
) { boundary(env,(),|env|gatk_rs::genotype_utils::flush(env,&buffer)); }

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_finishDiploidCounts(
    env:JNIEnv, _class:JClass, buffer:jni::objects::JDoubleArray,
)->jobject {object_result(env,|env|gatk_rs::genotype_utils::finish(env,&buffer))}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_approximateDiploidPls(
    env: JNIEnv,
    _class: JClass,
    pls: jni::objects::JIntArray,
    het: i32,
    hom_var: i32,
) {
    boundary(env, (), |env| {
        gatk_rs::genotype_utils::makeApproximateDiploidLog10LikelihoodsFromGQ(env, &pls, het, hom_var)
    });
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_RuGATKNormalizedGQ_normalized(
    env:JNIEnv, class:JClass, n:i32, hom_var:f64, het:f64, hom_ref:f64,
)->jobject {
    object_result(env, |env| gatk_rs::heterozygosity_calculator::doGenotypeCalculations(env,&class,n,hom_var,het,hom_ref))
}

use gatk_rs::left_align_and_trim_variants as left_align;

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignStart(
    env: JNIEnv,
    _class: JClass,
    tool: JObject,
) {
    boundary(env, (), |env| left_align::onTraversalStart(env, &tool));
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignHeader<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    tool: JObject,
    headers: JObject,
) -> jobject {
    object_result(env, |env| {
        left_align::createVCFHeaderLineList(env, &tool, &headers)
    })
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignApply(
    env: JNIEnv,
    _class: JClass,
    tool: JObject,
    vc: JObject,
    _reads: JObject,
    reference: JObject,
    _features: JObject,
) {
    boundary(env, (), |env| {
        left_align::apply(env, &tool, &vc, &reference)
    });
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignStreamABI(
    _env: JNIEnv,
    _class: JClass,
) -> jni::sys::jboolean {
    jni::sys::JNI_TRUE
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignVariants<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    tool: JObject,
    vc: JObject,
) -> jobject {
    object_result(env, |env| left_align::variantsForApply(env, &tool, &vc))
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignWrite(
    env: JNIEnv,
    _class: JClass,
    tool: JObject,
    vc: JObject,
    reference: JObject,
    max: jni::sys::jint,
) {
    boundary(env, (), |env| {
        left_align::writeVariant(env, &tool, &vc, &reference, max)
    });
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignHasAF(
    env: JNIEnv,
    _class: JClass,
    genotype: JObject,
) -> jni::sys::jboolean {
    boundary(env, 0, |env| {
        left_align::genotypeHasAlleleFraction(env, &genotype).map(Into::into)
    })
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignReference(
    _env: JNIEnv,
    _class: JClass,
    _tool: JObject,
) -> jni::sys::jboolean {
    left_align::requiresReference().into()
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignSuccess<'j>(
    env: JNIEnv<'j>,
    _class: JClass,
    _tool: JObject,
) -> jobject {
    object_result(env, left_align::onTraversalSuccess)
}
#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_leftAlignClose(
    env: JNIEnv,
    _class: JClass,
    tool: JObject,
) {
    boundary(env, (), |env| left_align::closeTool(env, &tool));
}

#[no_mangle]
pub extern "system" fn Java_org_rugatk_bindings_Annotations_tableMandatoryColumnMessage<'j>(
    env: JNIEnv<'j>, _class: JClass<'j>, columns: JObject<'j>, required: JObject<'j>,
) -> jobject {
    object_result(env, |env| gatk_rs::table_utils::checkMandatoryColumnsInJvm(env, &columns, &required))
}

mod allele_quality;
mod depth_fraction;
mod filtering_output_stats;
mod threshold;

mod hard_filters;
