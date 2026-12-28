//! Parsing and reduction of allele-specific strand tables.
#![allow(non_snake_case)]
use crate::allele_specific_annotation_data::{fields, parse_int, RawData};
use jni::{
    errors::{Error, Result},
    JNIEnv,
};
pub(crate) fn combineRawData(env: &mut JNIEnv, data: &RawData) -> Result<String> {
    let mut combined = vec![None; data.count];
    for row in &data.rows {
        let parsed = parseRawDataString(env, &row.value, row.indices.len())?;
        let mut sample = vec![None; data.count];
        for (counts, pos) in parsed.into_iter().zip(&row.indices) {
            if let Some(pos) = pos {
                sample[*pos] = Some(counts);
            }
        }
        crate::strand_bias_utils::combineAttributeMap(env, &mut combined, sample)?;
    }
    Ok(crate::strand_bias_utils::makeRawAnnotationString(&combined))
}

fn parseRawDataString(env: &mut JNIEnv, raw: &str, count: usize) -> Result<Vec<Vec<i32>>> {
    let cleaned;
    let text = if raw.starts_with('[') {
        cleaned = raw
            .chars()
            .skip(1)
            .take(raw.chars().count().saturating_sub(2))
            .filter(|c| !matches!(c, ' ' | '\t'..='\r'))
            .collect::<String>();
        &cleaned
    } else {
        raw
    };
    let parts: Vec<_> = text.split('|').collect();
    if parts.len() != count {
        env.throw_new("java/lang/IllegalStateException","Number of alleles and number of allele-specific entries do not match.  Allele-specific annotations should have an entry for each allele including the reference.")?;
        return Err(Error::JavaException);
    }

    parts
        .into_iter()
        .map(|s| {
            let mut counts = Vec::new();
            for part in fields(s, ',').into_iter().filter(|s| !s.is_empty()) {
                counts.push(parse_int(env, part)?)
            }
            Ok(counts)
        })
        .collect()
}

use crate::{
    allele_specific_annotation_data::{check_reference, decimal},
    annotation_values::{empty_map, put, string_key},
    gatk_vcf_constants::{AS_FISHER_STRAND_KEY, AS_SB_TABLE_KEY, AS_STRAND_ODDS_RATIO_KEY},
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
    strand_bias_test::StrandBiasTest,
};
use jni::objects::{JObject, JString};

fn count(row: &[i32], index: usize) -> HtsResult<i32> {
    row.get(index).copied().ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {}",
                row.len()
            ),
        )
    })
}

/// Preserve HashMap traversal, including calculations for alleles dropped from the final VC.
fn calculateReducedData(
    env: &mut JNIEnv,
    original: &JObject,
    reference: &JObject,
    counts: &[Vec<i32>],
    test: StrandBiasTest,
) -> HtsResult<Vec<Option<f64>>> {
    let map = env.new_object("java/util/HashMap", "()V", &[])?;
    for i in 0..counts.len() as i32 {
        let a = invoke!(env, original, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let a = env.auto_local(a);
        let idx = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[i.into()],
            )?
            .l()?;
        let idx = env.auto_local(idx);
        invoke!(
            env,
            &map,
            "put",
            "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&*a).into(), (&*idx).into()]
        )?;
    }
    let referenceIndex = invoke!(
        env,
        original,
        "indexOf",
        "(Ljava/lang/Object;)I",
        &[reference.into()]
    )?
    .i()?;
    let refCounts = &counts[referenceIndex as usize];
    let keys = invoke!(env, &map, "keySet", "()Ljava/util/Set;", &[])?.l()?;
    let it = invoke!(env, &keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    let mut result = vec![None; counts.len()];
    while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
        let allele = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
        let allele = env.auto_local(allele);
        if matches!(test, StrandBiasTest::FisherStrand)
            && invoke!(
                env,
                &*allele,
                "equals",
                "(Lhtsjdk/variant/variantcontext/Allele;Z)Z",
                &[reference.into(), true.into()]
            )?
            .z()?
        {
            continue;
        }
        let index = invoke!(
            env,
            &map,
            "get",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[(&*allele).into()]
        )?
        .l()?;
        let index = env.auto_local(index);
        let i = invoke!(env, &*index, "intValue", "()I", &[])?.i()? as usize;
        let alt = &counts[i];
        if !alt.is_empty() {
            let table = [
                count(refCounts, 0)?,
                count(refCounts, 1)?,
                count(alt, 0)?,
                count(alt, 1)?,
            ];
            result[i] = Some(test.calculate(env, table)?);
        }
    }
    Ok(result)
}

pub fn finalizeRawData<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    originalVC: &JObject,
    test: StrandBiasTest,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(32,|env|{
 let result=env.new_object("java/util/HashMap","()V",&[])?;
 let key=string_key(env,AS_SB_TABLE_KEY)?;
 if !invoke!(env,vc,"hasAttribute","(Ljava/lang/String;)Z",&[(&key).into()])?.z()?{return Ok(result);}
 let raw=invoke!(env,vc,"getAttributeAsString","(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",&[(&key).into(),(&JObject::null()).into()])?.l()?;
 if raw.is_null(){return Ok(result);}
 let raw:String=env.get_string(<&JString>::from(&raw))?.into();
 let original=invoke!(env,originalVC,"getAlleles","()Ljava/util/List;",&[])?.l()?;
 check_reference(env,&original)?;
 let reference=invoke!(env,originalVC,"getReference","()Lhtsjdk/variant/variantcontext/Allele;",&[])?.l()?;
 let n=invoke!(env,&original,"size","()I",&[])?.i()? as usize;
 let counts=parseRawDataString(env,&raw,n)?;
 let values=calculateReducedData(env,&original,&reference,&counts,test)?;
 let alleles=invoke!(env,vc,"getAlleles","()Ljava/util/List;",&[])?.l()?;
 let size=invoke!(env,&alleles,"size","()I",&[])?.i()?;
 let mut annotation=String::new();
 let mut projected=Vec::with_capacity(size as usize);
 for i in 0..size{
 let a=invoke!(env,&alleles,"get","(I)Ljava/lang/Object;",&[i.into()])?.l()?;
 let a=env.auto_local(a);
 let idx=invoke!(env,&original,"indexOf","(Ljava/lang/Object;)I",&[(&*a).into()])?.i()? as usize;
 projected.push(counts.get(idx).cloned());
 if i==0{continue;}
 if !annotation.is_empty(){annotation.push(',');}
 match values.get(idx){
 Some(Some(value))=>annotation.push_str(&decimal(env,"%.3f",*value)?),
 Some(None)=>annotation.push('.'),
 None=>crate::logging_utils::log(env,"org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_StrandBiasTest","warn","ERROR: VC allele not found in annotation alleles -- maybe there was trimming?")?,
 }
 }
 let finalKey=match test{StrandBiasTest::FisherStrand=>AS_FISHER_STRAND_KEY,StrandBiasTest::StrandOddsRatio=>AS_STRAND_ODDS_RATIO_KEY};
 let reduced=env.new_string(annotation)?;
 let raw=env.new_string(crate::strand_bias_utils::makeRawAnnotationString(&projected))?;
 put(env,&result,finalKey,&reduced)?;
 put(env,&result,AS_SB_TABLE_KEY,&raw)?;
 Ok(result)
 })
}

/// GenotypeGVCFs passes no read likelihoods. The AS GT-field calculation is empty.
pub(crate) fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    // Follow StrandBiasTest.annotate through the first SB value: lazy genotype
    // decoding can itself fail even when calculateAnnotationFromGTfield is empty.
    if invoke!(env, vc, "isVariant", "()Z", &[])?.z()?
        && invoke!(env, vc, "hasGenotypes", "()Z", &[])?.z()?
    {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            let it = invoke!(env, &gs, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
            let key = string_key(env, crate::gatk_vcf_constants::STRAND_BIAS_BY_SAMPLE_KEY)?;
            while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
                let gt = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let gt = env.auto_local(gt);
                if invoke!(
                    env,
                    &*gt,
                    "hasAnyAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()]
                )?
                .z()?
                {
                    break;
                }
            }
            Ok(())
        })?;
    }
    Ok(empty_map(env)?)
}

pub(crate) fn annotateRawData<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(empty_map(env)?)
}

/// HaplotypeCaller emits the same raw AS_SB_TABLE for both strand tests.
/// The read view already maps the retained VC alleles to likelihood rows.
pub(crate) fn annotateRawDataWithLikelihoods<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    reads: &crate::variant_annotator_engine::ReadLikelihoods<'_>,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(16, |env| {
        let result = env.new_object("java/util/HashMap", "()V", &[])?;
        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        check_reference(env, &alleles)?;
        let counts = crate::strand_bias_utils::computeSBAnnotation(
            env, reads.variant, reads.likelihoods, reads.isReverse,
        )?;
        let value = env.new_string(counts)?;
        put(env, &result, AS_SB_TABLE_KEY, &value)?;
        Ok(result)
    })
}
