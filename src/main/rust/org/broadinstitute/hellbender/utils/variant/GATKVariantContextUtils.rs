//! Variant-context operations used by VariantsToTable.
#![allow(non_snake_case)]
use crate::base_utils::{BaseSubstitutionType, SNPSubstitutionType};
use jni::{
    errors::{Error, Result},
    objects::{JByteArray, JObject, JString},
    JNIEnv,
};

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypeMergeType {
    UNIQUIFY,
    PRIORITIZE,
    UNSORTED,
    REQUIRE_UNIQUE,
}

pub fn mergedSampleName<'j>(
    env: &mut JNIEnv<'j>,
    trackName: &JObject,
    sampleName: &JObject,
    uniquify: bool,
) -> Result<JObject<'j>> {
    if !uniquify {
        return env.new_local_ref(sampleName);
    }
    let builder = env.new_object("java/lang/StringBuilder", "()V", &[])?;
    let dot = env.new_string(".")?;
    for part in [sampleName, dot.as_ref(), trackName] {
        env.call_method(
            &builder,
            "append",
            "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
            &[part.into()],
        )?;
    }
    env.call_method(builder, "toString", "()Ljava/lang/String;", &[])?
        .l()
}

fn non_null(env: &mut JNIEnv, context: &JObject) -> Result<()> {
    if context.is_null() {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "Null object is not allowed here.",
        )?;
        return Err(Error::JavaException);
    }
    Ok(())
}

fn first_base(env: &mut JNIEnv, allele: &JObject) -> Result<u8> {
    let bases = JByteArray::from(env.call_method(allele, "getBases", "()[B", &[])?.l()?);
    let mut first = [0_i8];
    env.get_byte_array_region(&bases, 0, &mut first)?;
    Ok(first[0] as u8)
}

pub fn getSNPSubstitutionType(env: &mut JNIEnv, context: &JObject) -> Result<BaseSubstitutionType> {
    non_null(env, context)?;
    if !env.call_method(context, "isSNP", "()Z", &[])?.z()?
        || !env.call_method(context, "isBiallelic", "()Z", &[])?.z()?
    {
        let display = JString::from(
            env.call_method(context, "toString", "()Ljava/lang/String;", &[])?
                .l()?,
        );
        let display: String = env.get_string(&display)?.into();
        env.throw_new(
            "java/lang/IllegalArgumentException",
            format!("Requested SNP substitution type for bialleic non-SNP {display}"),
        )?;
        return Err(Error::JavaException);
    }
    let reference = env
        .call_method(
            context,
            "getReference",
            "()Lhtsjdk/variant/variantcontext/Allele;",
            &[],
        )?
        .l()?;
    let r = first_base(env, &reference)?;
    let alt = env
        .call_method(
            context,
            "getAlternateAllele",
            "(I)Lhtsjdk/variant/variantcontext/Allele;",
            &[0.into()],
        )?
        .l()?;
    Ok(SNPSubstitutionType(r, first_base(env, &alt)?))
}

pub fn isTransition(env: &mut JNIEnv, context: &JObject) -> Result<bool> {
    non_null(env, context)?;
    Ok(getSNPSubstitutionType(env, context)? == BaseSubstitutionType::Transition)
}
