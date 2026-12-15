//! Phred-scaled posterior extraction used by HomRefBlock.
#![allow(non_snake_case)]
use crate::{
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JIntArray, JObject, JObjectArray},
    JNIEnv,
};

fn parse(env: &mut JNIEnv, s: &JObject) -> HtsResult<i32> {
    if !s.is_null() && !env.is_instance_of(s, "java/lang/String")? {
        return Err(Failure(
            3,
            "java.lang.ClassCastException: Expected a String posterior".into(),
        ));
    }
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[s.into()],
        )?
        .i()?)
}
fn unbox(env: &mut JNIEnv, value: &JObject) -> HtsResult<i32> {
    if value.is_null() {
        return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.List.get(int)\" is null".into()));
    }
    if !env.is_instance_of(value, "java/lang/Integer")? {
        return Err(Failure(
            3,
            "java.lang.ClassCastException: Expected an Integer posterior".into(),
        ));
    }
    Ok(invoke!(env, value, "intValue", "()I", &[])?.i()?)
}
pub fn extractInts(env: &mut JNIEnv, value: &JObject) -> HtsResult<Vec<i32>> {
    if !value.is_null() && env.is_instance_of(value, "java/util/List")? {
        let first = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
        let strings = !first.is_null() && env.is_instance_of(&first, "java/lang/String")?;
        let n = invoke!(env, value, "size", "()I", &[])?.i()?;
        let mut values = Vec::with_capacity(n as usize);
        if strings {
            let it = invoke!(env, value, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let item = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let item = env.auto_local(item);
                values.push(parse(env, &item)?);
            }
        } else {
            let item = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
            if item.is_null() {
                return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of \"java.util.List.get(int)\" is null".into()));
            }
            if !env.is_instance_of(&item, "java/lang/Integer")? {
                let class = env.get_object_class(item)?;
                let name = crate::reference_types::text(env, &class, "getCanonicalName")?;
                return Err(Failure(3,format!("java.lang.IllegalStateException: BUG: The AC values should be an Integer, but was {name}")));
            }
            for i in 0..n {
                let item = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let item = env.auto_local(item);
                values.push(unbox(env, &item)?);
            }
        }
        Ok(values)
    } else if !value.is_null() && env.is_instance_of(value, "java/lang/Integer")? {
        Ok(vec![unbox(env, value)?])
    } else if !value.is_null() && env.is_instance_of(value, "java/lang/String")? {
        Ok(vec![parse(env, value)?])
    } else {
        Err(Failure(
            3,
            "java.lang.IllegalArgumentException: VCF does not have properly formatted MLEAC or AC."
                .into(),
        ))
    }
}

pub fn parsePosteriorsIntoPhredSpace<'j>(
    env: &mut JNIEnv<'j>,
    g: &JObject,
) -> HtsResult<JIntArray<'j>> {
    let key = env.new_string(crate::gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY)?;
    let pp = invoke!(
        env,
        g,
        "getExtendedAttribute",
        "(Ljava/lang/String;)Ljava/lang/Object;",
        &[(&key).into()]
    )?
    .l()?;
    let string = !pp.is_null() && env.is_instance_of(&pp, "java/lang/String")?;
    if pp.is_null()
        || (string && invoke!(env, &pp, "charAt", "(I)C", &[0.into()])?.c()? == u16::from(b'.'))
    {
        return Ok(invoke!(env, g, "getPL", "()[I", &[])?.l()?.into());
    }
    let values = if string {
        let comma = env.new_string(",")?;
        let parts = JObjectArray::from(
            invoke!(
                env,
                &pp,
                "split",
                "(Ljava/lang/String;)[Ljava/lang/String;",
                &[(&comma).into()]
            )?
            .l()?,
        );
        let n = env.get_array_length(&parts)?;
        let mut values = Vec::with_capacity(n as usize);
        for i in 0..n {
            let field = env.get_object_array_element(&parts, i)?;
            let field = env.auto_local(field);
            values.push(parse(env, &field)?);
        }
        values
    } else {
        extractInts(env, &pp)?
    };
    let arr = env.new_int_array(values.len() as i32)?;
    env.set_int_array_region(&arr, 0, &values)?;
    Ok(arr)
}
