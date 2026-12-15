//! TandemRepeat with the reference window of the current germline locus.
#![allow(non_snake_case)]
use crate::{
    annotation_values::{empty_map, put},
    gatk_variant_context_utils::tandem::{getNumTandemRepeatUnits, TandemRepeatUnits},
    gatk_vcf_constants::{REPEATS_PER_ALLELE_KEY, REPEAT_UNIT_KEY, STR_PRESENT_KEY},
    instance_method::invoke,
    reference_context::ReferenceContext,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

fn attributes<'j>(env: &mut JNIEnv<'j>, data: TandemRepeatUnits) -> HtsResult<JObject<'j>> {
    let result = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let yes = env
        .get_static_field("java/lang/Boolean", "TRUE", "Ljava/lang/Boolean;")?
        .l()?;
    put(env, &result, STR_PRESENT_KEY, &yes)?;
    let unit = env.byte_array_from_slice(&data.repeatUnit)?;
    let ru = env.new_object("java/lang/String", "([B)V", &[(&unit).into()])?;
    put(env, &result, REPEAT_UNIT_KEY, &ru)?;
    let repeats = env.new_object("java/util/ArrayList", "()V", &[])?;
    for length in data.lengths {
        let n = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[length.into()],
            )?
            .l()?;
        let n = env.auto_local(n);
        invoke!(
            env,
            &repeats,
            "add",
            "(Ljava/lang/Object;)Z",
            &[(&*n).into()]
        )?
        .z()?;
    }
    put(env, &result, REPEATS_PER_ALLELE_KEY, &repeats)?;
    Ok(env
        .call_static_method(
            "java/util/Collections",
            "unmodifiableMap",
            "(Ljava/util/Map;)Ljava/util/Map;",
            &[(&result).into()],
        )?
        .l()?)
}

pub fn annotate<'j>(
    env: &mut JNIEnv<'j>,
    reference: &mut ReferenceContext<'_, 'j>,
    vc: &JObject,
) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    if !invoke!(env, vc, "isIndel", "()Z", &[])?.z()? {
        return Ok(empty_map(env)?);
    }
    let bases = reference.getBases(env)?;
    let bases = env.auto_local(bases);
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    let window=reference.getWindow().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getStart()\" because the return value of \"org.broadinstitute.hellbender.engine.ReferenceContext.getWindow()\" is null".into()))?.getStart();
    let offset = start.wrapping_add(1).wrapping_sub(window);
    env.with_local_frame_returning_local(18, |env| {
        let length = env.get_array_length(&*bases)?;
        let suffix = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([BII)[B",
                &[(&*bases).into(), offset.into(), length.into()],
            )?
            .l()?;
        let remaining = env.convert_byte_array(JByteArray::from(suffix))?;
        match getNumTandemRepeatUnits(env, vc, &remaining)? {
            Some(data) => attributes(env, data),
            None => Ok(empty_map(env)?),
        }
    })
}

pub fn getNumTandemRepeatUnitsForEvent<'j>(
    env: &mut JNIEnv<'j>,
    reference: &mut ReferenceContext<'_, 'j>,
    event: &crate::haplotype_event::Event,
) -> HtsResult<Option<TandemRepeatUnits>> {
    let bases = reference.getBases(env)?;
    let bases = env.auto_local(bases);
    let window=reference.getWindow().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getStart()\" because the return value of \"org.broadinstitute.hellbender.engine.ReferenceContext.getWindow()\" is null".into()))?;
    let offset = event
        .getStart()
        .wrapping_add(1)
        .wrapping_sub(window.getStart());
    env.with_local_frame(10, |env| {
        let length = env.get_array_length(&*bases)?;
        let suffix = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([BII)[B",
                &[(&*bases).into(), offset.into(), length.into()],
            )?
            .l()?;
        let remaining = env.convert_byte_array(JByteArray::from(suffix))?;
        let alt = env
            .call_static_method(
                "java/util/Collections",
                "singletonList",
                "(Ljava/lang/Object;)Ljava/util/List;",
                &[event.altAllele().into()],
            )?
            .l()?;
        crate::gatk_variant_context_utils::tandem::getNumTandemRepeatUnitsForAlleles(
            env,
            event.refAllele(),
            &alt,
            &remaining,
        )
    })
}
