//! RankSumTest.annotate without read likelihoods in GenotypeGVCFs.
use crate::{
    annotation_values::empty_map,
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

pub fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    if vc.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: vc is null".into(),
        ));
    }
    let gs = invoke!(
        env,
        vc,
        "getGenotypes",
        "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
        &[]
    )?
    .l()?;
    let gs = env.auto_local(gs);
    if !gs.is_null() {
        // Preserve lazy genotype decoding. With no likelihoods both quality lists stay empty.
        invoke!(env, &*gs, "isEmpty", "()Z", &[])?.z()?;
    }
    Ok(empty_map(env)?)
}
