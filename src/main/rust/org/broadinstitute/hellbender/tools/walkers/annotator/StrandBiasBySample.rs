//! Per-genotype FORMAT/SB from informative reads.
#![allow(non_snake_case)]
use crate::{
    gatk_vcf_constants::STRAND_BIAS_BY_SAMPLE_KEY,
    strand_bias_test::{getContingencyTable, SampleStrands},
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};
use std::sync::atomic::AtomicBool;

pub(crate) fn annotateWithoutLikelihoods(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    builder: &JObject,
) -> HtsResult<()> {
    annotate(env, vc, gt, builder, None)
}

pub fn annotate(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    builder: &JObject,
    likelihoods: Option<&SampleStrands>,
) -> HtsResult<()> {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if vc.is_null() || gt.is_null() || builder.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ));
    }
    let key = env.auto_local(env.new_string(STRAND_BIAS_BY_SAMPLE_KEY)?);
    if invoke!(
        env,
        gt,
        "hasExtendedAttribute",
        "(Ljava/lang/String;)Z",
        &[(&*key).into()]
    )?
    .z()? && likelihoods.is_none()
    {
        return Ok(());
    }
    let sample = match likelihoods {
        Some(s) if invoke!(env, gt, "isCalled", "()Z", &[])?.z()? => s,
        _ => return crate::annotation_utils::warnMissingLikelihoods(
            env, vc, "org.broadinstitute.hellbender.tools.walkers.annotator.StrandBiasBySample", &WARNED,
        ),
    };
    env.with_local_frame(12, |env| -> HtsResult<()> {
        sample.likelihoods.validateSample(env, gt)?;
        let table = getContingencyTable(env, vc, std::slice::from_ref(sample), 0)?;
        // StrandBiasTest distinguishes an ArrayList from arrays and strings.
        let list = env.new_object("java/util/ArrayList", "(I)V", &[4.into()])?;
        for value in table {
            let boxed = env.call_static_method(
                "java/lang/Integer", "valueOf", "(I)Ljava/lang/Integer;", &[value.into()],
            )?.l()?;
            invoke!(env, &list, "add", "(Ljava/lang/Object;)Z", &[(&boxed).into()])?;
        }
        invoke!(env, builder, "attribute",
            "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&*key).into(), (&list).into()])?;
        Ok(())
    })
}

pub fn getKeyNames() -> [&'static str; 1] {
    [STRAND_BIAS_BY_SAMPLE_KEY]
}
