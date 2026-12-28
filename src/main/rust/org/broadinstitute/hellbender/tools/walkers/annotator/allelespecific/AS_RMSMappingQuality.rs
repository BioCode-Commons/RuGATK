//! Allele-specific raw mapping quality sums and RMS reduction.
#![allow(non_snake_case)]
use crate::allele_specific_annotation_data::{decimal, fields, parse_double, RawData};
use jni::{errors::Result, JNIEnv};
pub(crate) fn combineRawData(env: &mut JNIEnv, data: &RawData) -> Result<String> {
    let mut totals: Vec<Option<f64>> = vec![None; data.count];
    for row in &data.rows {
        let mut sample = vec![None; data.count];
        for (i, s) in fields(&row.value, '|').into_iter().enumerate() {
            let pos = row.target(env, i)?;
            let value = if s.is_empty() {
                None
            } else {
                Some(parse_double(env, s)?)
            };
            if let Some(pos) = pos {
                sample[pos] = value;
            }
        }
        for (sum, value) in totals.iter_mut().zip(sample) {
            if let Some(value) = value {
                *sum = Some(sum.map_or(value, |n| n + value));
            }
        }
    }
    let mut output = Vec::with_capacity(data.count);
    for n in totals {
        output.push(decimal(env, "%.2f", n.unwrap_or(0.0))?)
    }
    Ok(output.join("|"))
}

use crate::{
    annotation_values::{put, string_key},
    gatk_vcf_constants::{AS_RAW_RMS_MAPPING_QUALITY_KEY, AS_RMS_MAPPING_QUALITY_KEY},
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    rms_mapping_quality::{has, rawString, rms},
};
use jni::objects::{JIntArray, JObject, JString};
use std::sync::atomic::{AtomicBool, Ordering};
const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_RMSMappingQuality";

pub(crate) fn annotateRawDataWithLikelihoods(
    env: &mut JNIEnv,
    reads: &crate::variant_annotator_engine::ReadLikelihoods,
) -> HtsResult<String> {
    let likelihoods = reads.likelihoods;
    let mut totals = vec![0.0; likelihoods.allele_count];
    for sample in likelihoods.samples {
        let matrix = sample.likelihoods;
        if matrix.numberOfAlleles() as usize != totals.len()
            || matrix.evidenceCount() as usize != sample.evidence.len()
        {
            return Err(Failure(3, "allele likelihood matrix dimensions do not match evidence".into()));
        }
        let best = crate::allele_likelihoods::bestAllelesBreakingTies(
            env, matrix, likelihoods.reference, likelihoods.natural_log,
        )?;
        for (ba, read) in best.zip(sample.evidence) {
            let mq = read.mapping_quality;
            if ba.isInformative() && mq != crate::quality_utils::MAPPING_QUALITY_UNAVAILABLE {
                if let Some(row) = ba.allele {
                    totals[row] += f64::from(mq.wrapping_mul(mq));
                }
            }
        }
    }
    let mut output = String::new();
    for &row in reads.variant.allele_rows {
        if !output.is_empty() {
            output.push('|');
        }
        output.push_str(&decimal(env, "%.2f", totals[row])?);
    }
    Ok(output)
}

pub fn getADcounts(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Option<Vec<i32>>> {
    env.with_local_frame(10,|env|{
 let gs=invoke!(env,vc,"getGenotypes","()Lhtsjdk/variant/variantcontext/GenotypesContext;",&[])?.l()?;
 if gs.is_null() || invoke!(env,&gs,"size","()I",&[])?.i()?==0{
 static GENOTYPE_LOGGER:AtomicBool=AtomicBool::new(false);
 if !GENOTYPE_LOGGER.swap(true,Ordering::Relaxed){crate::logging_utils::log(env,OWNER,"warn","VC does not have genotypes -- annotations were calculated in wrong order")?;}
 return Ok(None);
 }
 let n=invoke!(env,vc,"getNAlleles","()I",&[])?.i()? as usize;
 let mut sums=vec![0_i32;n];
 let mut counts=vec![0_i32;n];
 let it=invoke!(env,&gs,"iterator","()Ljava/util/Iterator;",&[])?.l()?;
 while invoke!(env,&it,"hasNext","()Z",&[])?.z()?{
 let gt=invoke!(env,&it,"next","()Ljava/lang/Object;",&[])?.l()?;
 let gt=env.auto_local(gt);
 if invoke!(env,&*gt,"hasAD","()Z",&[])?.z()? && n>1{
 let ad=JIntArray::from(invoke!(env,&*gt,"getAD","()[I",&[])?.l()?);
 let ad=env.auto_local(ad);
 let len=env.get_array_length(&*ad)? as usize;
 if len<n{return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {len}",len.max(1))));}
 env.get_int_array_region(&*ad,1,&mut counts[1..])?;
 for i in 1..n {sums[i]=sums[i].wrapping_add(counts[i]);}
 }
 }
 Ok(Some(sums))
 })
}

fn parseRawDataString(
    env: &mut JNIEnv,
    original: &JObject,
    raw: &str,
) -> HtsResult<Vec<Option<f64>>> {
    crate::allele_specific_annotation_data::check_reference(env, original)?;
    let count = invoke!(env, original, "size", "()I", &[])?.i()? as usize;
    let mut values = vec![None; count];
    for (i, token) in fields(raw, '|').into_iter().enumerate() {
        let Some(slot) = values.get_mut(i) else {
            invoke!(
                env,
                original,
                "get",
                "(I)Ljava/lang/Object;",
                &[(i as i32).into()]
            )?;
            return Err(Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {count}")));
        };
        if !token.is_empty() {
            *slot = Some(parse_double(env, token)?);
        }
    }
    Ok(values)
}

fn makeFinalizedAnnotationString(
    env: &mut JNIEnv,
    vc: &JObject,
    original: &JObject,
    values: &[Option<f64>],
) -> HtsResult<(String, String)> {
    let counts = getADcounts(env, vc)?;
    let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
    let n = invoke!(env, &alleles, "size", "()I", &[])?.i()?;
    let mut projected = Vec::with_capacity(n as usize);
    let mut result = String::new();
    for i in 0..n {
        let allele = invoke!(env, &alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let allele = env.auto_local(allele);
        let index = invoke!(
            env,
            original,
            "indexOf",
            "(Ljava/lang/Object;)I",
            &[(&*allele).into()]
        )?
        .i()?;
        let value = values.get(index as usize);
        projected.push(value.copied().flatten().unwrap_or(0.0));
        if i == 0 {
            continue;
        }
        if !result.is_empty() {
            result.push(',');
        }
        match value {
            Some(Some(squares)) => {
                let counts=counts.as_ref().ok_or_else(||Failure(3,"java.lang.NullPointerException: Cannot invoke \"java.util.Map.get(Object)\" because \"variantADs\" is null".into()))?;
                let mq = rms(env, *squares, i64::from(counts[i as usize]))?;
                result.push_str(&decimal(env, "%.2f", mq)?);
            }
            Some(None) => result.push('.'),
            None => {
                static ALLELE_LOGGER: AtomicBool = AtomicBool::new(false);
                if !ALLELE_LOGGER.swap(true, Ordering::Relaxed) {
                    crate::logging_utils::log(env,OWNER,"warn","ERROR: VC allele is not found in annotation alleles -- maybe there was trimming?")?;
                }
            }
        }
    }
    let raw = projected
        .into_iter()
        .map(|x| decimal(env, "%.2f", x))
        .collect::<Result<Vec<_>>>()?
        .join("|");
    Ok((result, raw))
}

pub fn finalizeRawData<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    originalVC: &JObject,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(28, |env| {
        let key = string_key(env, AS_RAW_RMS_MAPPING_QUALITY_KEY)?;
        let result = env.new_object("java/util/HashMap", "()V", &[])?;
        if !has(env, vc, &key)? {
            return Ok(result);
        }
        let raw = rawString(env, vc, &key)?;
        if raw.is_null() {
            return Ok(result);
        }
        let raw: String = env.get_string(<&JString>::from(&raw))?.into();
        let original = invoke!(env, originalVC, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let values = parseRawDataString(env, &original, &raw)?;
        let (finalized, raw) = makeFinalizedAnnotationString(env, vc, &original, &values)?;
        let finalized = env.new_string(finalized)?;
        put(env, &result, AS_RMS_MAPPING_QUALITY_KEY, &finalized)?;
        let raw = env.new_string(raw)?;
        put(env, &result, AS_RAW_RMS_MAPPING_QUALITY_KEY, &raw)?;
        Ok(result)
    })
}

/// Both annotate and annotateRawData return an immutable empty map without likelihoods.
pub(crate) fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    Ok(crate::annotation_values::empty_map(env)?)
}
