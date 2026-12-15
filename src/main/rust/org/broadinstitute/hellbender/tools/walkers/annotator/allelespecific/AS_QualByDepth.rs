//! Allele-specific quality by depth, GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    annotation_utils::{encodeValueList, joinValues},
    annotation_values::{empty_map, put, string_key},
    gatk_vcf_constants::{
        AS_QUAL_BY_DEPTH_KEY, AS_QUAL_KEY, AS_RAW_QUAL_APPROX_KEY, AS_VARIANT_DEPTH_KEY,
    },
    instance_method::invoke,
    qual_by_depth::germline::fixTooHighQD,
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JIntArray, JObject, JObjectArray},
    JNIEnv,
};

fn has(env: &mut JNIEnv, vc: &JObject, key: &JObject) -> HtsResult<bool> {
    Ok(invoke!(
        env,
        vc,
        "hasAttribute",
        "(Ljava/lang/String;)Z",
        &[key.into()]
    )?
    .z()?)
}

fn rawString<'j>(env: &mut JNIEnv<'j>, vc: &JObject, key: &JObject) -> HtsResult<JObject<'j>> {
    let default = env.new_string("")?;
    Ok(invoke!(
        env,
        vc,
        "getAttributeAsString",
        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[key.into(), (&default).into()]
    )?
    .l()?)
}

fn split<'j>(env: &mut JNIEnv<'j>, input: &JObject, limit: i32) -> HtsResult<JObjectArray<'j>> {
    let delimiter = env.new_string(r"\|")?;
    Ok(JObjectArray::from(
        invoke!(
            env,
            input,
            "split",
            "(Ljava/lang/String;I)[Ljava/lang/String;",
            &[(&delimiter).into(), limit.into()]
        )?
        .l()?,
    ))
}

fn parseInt(env: &mut JNIEnv, value: &JObject) -> HtsResult<i32> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[value.into()],
        )?
        .i()?)
}

pub fn parseQualList(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Vec<i32>> {
    env.with_local_frame(16,|env|{
  let quality=string_key(env,AS_QUAL_KEY)?;
  if has(env,vc,&quality)? {
   let list=invoke!(env,vc,"getAttributeAsList","(Ljava/lang/String;)Ljava/util/List;",&[(&quality).into()])?.l()?;
   let n=invoke!(env,&list,"size","()I",&[])?.i()?;
   if n!=invoke!(env,vc,"getNAlleles","()I",&[])?.i()?-1{
    return Err(Failure(3,"java.lang.IllegalStateException: Number of AS_QUAL values doesn't match the number of alternate alleles.".into()));
   }
   let mut out=Vec::with_capacity(n as usize);
   let it=invoke!(env,&list,"iterator","()Ljava/util/Iterator;",&[])?.l()?;
   while invoke!(env,&it,"hasNext","()Z",&[])?.z()?{
    let value=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
    let value=env.auto_local(value);
    let text=invoke!(env,&*value,"toString","()Ljava/lang/String;",&[])?.l()?;
    let text=env.auto_local(text);
    out.push(parseInt(env,&text)?);
   }
   return Ok(out);
  }
  let approx=string_key(env,AS_RAW_QUAL_APPROX_KEY)?;
  if !has(env,vc,&approx)? {return Ok(Vec::new());}
  let raw=rawString(env,vc,&approx)?;
  let pattern=env.new_string(r"\[\]\s")?;
  let empty=env.new_string("")?;
  let raw=invoke!(env,&raw,"replaceAll","(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",&[(&pattern).into(),(&empty).into()])?.l()?;
  let values=split(env,&raw,-1)?;
  let n=env.get_array_length(&values)?;
  if n!=invoke!(env,vc,"getNAlleles","()I",&[])?.i()?{
   return Err(Failure(3,"java.lang.IllegalStateException: Number of AS_QUALapprox values doesn't match the number of alleles in the variant context.".into()));
  }
  (1..n).map(|i|{
   let token=env.get_object_array_element(&values,i)?;
   let token=env.auto_local(token);
   if invoke!(env,&*token,"isEmpty","()Z",&[])?.z()?{Ok(0)}else{parseInt(env,&token)}
  }).collect()
 })
}

fn bounds(i: usize, n: usize, array: bool) -> Failure {
    let class = if array {
        "ArrayIndexOutOfBoundsException"
    } else {
        "IndexOutOfBoundsException"
    };
    Failure(
        3,
        format!("java.lang.{class}: Index {i} out of bounds for length {n}"),
    )
}

pub fn getAlleleDepths(env: &mut JNIEnv, genotypes: &JObject) -> HtsResult<Option<Vec<i32>>> {
    env.with_local_frame(12, |env| {
        let first = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut depths = loop {
            if !invoke!(env, &first, "hasNext", "()Z", &[])?.z()? {
                return Ok(None);
            }
            let g = invoke!(env, &first, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let g = env.auto_local(g);
            if invoke!(env, &*g, "hasAD", "()Z", &[])?.z()? {
                let ad = JIntArray::from(invoke!(env, &*g, "getAD", "()[I", &[])?.l()?);
                break vec![0_i32; env.get_array_length(&ad)? as usize];
            }
        };
        let it = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut counts = Vec::new();
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let g = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let g = env.auto_local(g);
            if !invoke!(env, &*g, "isHet", "()Z", &[])?.z()?
                && !invoke!(env, &*g, "isHomVar", "()Z", &[])?.z()?
            {
                continue;
            }
            if !invoke!(env, &*g, "hasAD", "()Z", &[])?.z()? {
                continue;
            }
            let ad = JIntArray::from(invoke!(env, &*g, "getAD", "()[I", &[])?.l()?);
            let ad = env.auto_local(ad);
            counts.resize(env.get_array_length(&*ad)? as usize, 0);
            env.get_int_array_region(&*ad, 0, &mut counts)?;
            let total = crate::math_utils::sum_ints(&counts) as i32;
            let first = *counts.first().ok_or_else(|| bounds(0, 0, true))?;
            if total.wrapping_sub(first) > 1 {
                for (i, &x) in counts.iter().enumerate() {
                    if i >= depths.len() {
                        return Err(bounds(i, depths.len(), true));
                    }
                    depths[i] = depths[i].wrapping_add(x);
                }
            }
        }
        Ok(Some(depths))
    })
}

pub fn finalizeRawGVCFVarDPValues<'j>(
    env: &mut JNIEnv<'j>,
    raw: &JObject,
    expected: i32,
) -> HtsResult<JObject<'j>> {
    if raw.is_null() {
        return Ok(JObject::null());
    }
    env.with_local_frame_returning_local(8, |env| {
        let parts = split(env, raw, 0)?;
        let n = env.get_array_length(&parts)?;
        if n != expected.wrapping_add(1) {
            return Ok(JObject::null());
        }
        let list = env
            .call_static_method(
                "java/util/Arrays",
                "asList",
                "([Ljava/lang/Object;)Ljava/util/List;",
                &[(&parts).into()],
            )?
            .l()?;
        let sub = invoke!(
            env,
            &list,
            "subList",
            "(II)Ljava/util/List;",
            &[1.into(), (n - 1).into()]
        )?
        .l()?;
        let delimiter = env.new_string(",")?;
        Ok(env
            .call_static_method(
                "java/lang/String",
                "join",
                "(Ljava/lang/CharSequence;Ljava/lang/Iterable;)Ljava/lang/String;",
                &[(&delimiter).into(), (&sub).into()],
            )?
            .l()?)
    })
}

pub fn finalizeRawData<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    originalVC: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(32, |env| {
        let quality = string_key(env, AS_QUAL_KEY)?;
        let approx = string_key(env, AS_RAW_QUAL_APPROX_KEY)?;
        if !has(env, vc, &quality)? && !has(env, vc, &approx)? {
            return Ok(JObject::null());
        }
        let gs = invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?
        .l()?;
        if gs.is_null() || invoke!(env, &gs, "isEmpty", "()Z", &[])?.z()? {
            return Ok(JObject::null());
        }
        let key = string_key(env, AS_VARIANT_DEPTH_KEY)?;
        let from_raw = has(env, originalVC, &key)?;
        let depths = if from_raw {
            let raw = rawString(env, originalVC, &key)?;
            let tokens = split(env, &raw, 0)?;
            (0..env.get_array_length(&tokens)?)
                .map(|i| {
                    let token = env.get_object_array_element(&tokens, i)?;
                    let token = env.auto_local(token);
                    parseInt(env, &token)
                })
                .collect::<HtsResult<Vec<_>>>()?
        } else if let Some(depths) = getAlleleDepths(env, &gs)? {
            depths
        } else {
            return Ok(JObject::null());
        };
        let qualities = parseQualList(env, vc)?;
        let depth = |i: usize| {
            depths
                .get(i)
                .copied()
                .map(f64::from)
                .ok_or_else(|| bounds(i, depths.len(), !from_raw))
        };
        let reference = depth(0)?;
        let mut qds = Vec::with_capacity(qualities.len());
        for (i, &q) in qualities.iter().enumerate() {
            let qd = f64::from(q) / (depth(i + 1)? + reference);
            qds.push(fixTooHighQD(env, qd)?);
        }
        let result = env.new_object("java/util/HashMap", "()V", &[])?;
        let encoded = encodeValueList(env, &qds, "%.2f")?;
        put(env, &result, AS_QUAL_BY_DEPTH_KEY, &encoded)?;
        if has(env, vc, &approx)? {
            let items =
                env.new_object_array(qualities.len() as i32, "java/lang/Integer", JObject::null())?;
            for (i, q) in qualities.into_iter().enumerate() {
                let value = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[q.into()],
                    )?
                    .l()?;
                let value = env.auto_local(value);
                env.set_object_array_element(&items, i as i32, &*value)?;
            }
            let value = joinValues(env, &items)?;
            put(env, &result, AS_RAW_QUAL_APPROX_KEY, &value)?;
        }
        Ok(result)
    })
}

pub fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(8, |env| {
        let result = finalizeRawData(env, vc, vc)?;
        if result.is_null() {
            return Ok(empty_map(env)?);
        }
        let key = string_key(env, AS_QUAL_BY_DEPTH_KEY)?;
        let value = invoke!(
            env,
            &result,
            "get",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&key).into()]
        )?
        .l()?;
        Ok(env
            .call_static_method(
                "java/util/Collections",
                "singletonMap",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
                &[(&key).into(), (&value).into()],
            )?
            .l()?)
    })
}

pub fn annotateRawData<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(empty_map(env)?)
}

use crate::allele_specific_annotation_data::{fields, RawData, RawRow};
use jni::errors::Result as JniResult;

/// Each input row is keyed by its remapped alleles. A repeated allele
/// overwrites the earlier entry before it contributes to the combined map.
fn parseRawDataString(env: &mut JNIEnv, row: &RawRow, count: usize) -> JniResult<Vec<Option<i32>>> {
    let mut parsed = vec![None; count];
    for (i, field) in fields(&row.value, '|').into_iter().enumerate() {
        let target = row.target(env, i)?;
        // Integer.parseInt rejects surrounding whitespace. Parse even dropped alleles.
        let value = if field.is_empty() || field == "." {
            None
        } else {
            let text = env.new_string(field)?;
            let text = env.auto_local(text);
            Some(
                env.call_static_method(
                    "java/lang/Integer",
                    "parseInt",
                    "(Ljava/lang/String;)I",
                    &[(&*text).into()],
                )?
                .i()?,
            )
        };
        if let Some(pos) = target {
            parsed[pos] = value;
        }
    }
    Ok(parsed)
}

fn combineAttributeMap(toAdd: &[Option<i32>], combined: &mut [i32]) {
    for (value, total) in toAdd.iter().zip(combined) {
        if let Some(value) = value {
            *total = total.wrapping_add(*value);
        }
    }
}

fn makeRawAnnotationString(env: &mut JNIEnv, combined: &[i32]) -> JniResult<String> {
    let fmt = env.new_string("%d")?;
    let fmt = env.auto_local(fmt);
    let mut joined = String::new();
    for &value in combined {
        let part: String = env.with_local_frame(8, |env| -> JniResult<String> {
            let boxed = env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[value.into()],
                )?
                .l()?;
            let args = env.new_object_array(1, "java/lang/Object", boxed)?;
            let s = env
                .call_static_method(
                    "java/lang/String",
                    "format",
                    "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                    &[(&*fmt).into(), (&args).into()],
                )?
                .l()?;
            let value = env.get_string(&s.into())?.into();
            Ok(value)
        })?;
        if !joined.is_empty() {
            joined.push('|');
        }
        joined.push_str(&part);
    }
    Ok(joined)
}

pub(crate) fn combineRawData(env: &mut JNIEnv, data: &RawData) -> JniResult<String> {
    let mut combined = vec![0; data.count];
    for row in &data.rows {
        let parsed = parseRawDataString(env, row, data.count)?;
        combineAttributeMap(&parsed, &mut combined);
    }
    makeRawAnnotationString(env, &combined)
}
