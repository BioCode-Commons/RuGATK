//! FORMAT/SB path for GenotypeGVCFs, where read likelihoods are absent.
#![allow(non_snake_case)]
use crate::{
    annotation_values::{empty_map, string_key},
    gatk_vcf_constants::{FISHER_STRAND_KEY, STRAND_BIAS_BY_SAMPLE_KEY, STRAND_ODDS_RATIO_KEY},
    instance_method::invoke,
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

#[derive(Clone, Copy)]
pub enum StrandBiasTest {
    FisherStrand,
    StrandOddsRatio,
}

fn integer(env: &mut JNIEnv, s: &JObject) -> HtsResult<i32> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "parseInt",
            "(Ljava/lang/String;)I",
            &[s.into()],
        )?
        .i()?)
}

fn encodeSBBS(env: &mut JNIEnv, value: &JObject) -> HtsResult<[i32; 4]> {
    let mut result = [0; 4];
    if env.is_instance_of(value, "java/lang/String")? {
        let comma = string_key(env, ",")?;
        let tokenizer = env.new_object(
            "java/util/StringTokenizer",
            "(Ljava/lang/String;Ljava/lang/String;Z)V",
            &[value.into(), (&comma).into(), false.into()],
        )?;
        for x in &mut result {
            let token = invoke!(env, &tokenizer, "nextToken", "()Ljava/lang/String;", &[])?.l()?;
            *x = integer(env, &token)?;
        }
        return Ok(result);
    }
    let unexpected = || {
        Failure(
            3,
            "org.broadinstitute.hellbender.exceptions.GATKException: Unexpected SB type".into(),
        )
    };
    let class = env.get_object_class(value)?;
    let list = env.find_class("java/util/ArrayList")?;
    if !env.is_same_object(&class, &list)? {
        return Err(unexpected());
    }
    let first = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
    let strings = env.is_instance_of(&first, "java/lang/String")? && !first.is_null();
    if !strings && (first.is_null() || !env.is_instance_of(&first, "java/lang/Integer")?) {
        return Err(unexpected());
    }
    let len = invoke!(env, value, "size", "()I", &[])?.i()?;
    // The string-list overload parses every token before encoding the four slots.
    for i in 0..len {
        let v = invoke!(env, value, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
        let v = env.auto_local(v);
        let x = if strings {
            let s = invoke!(env, &*v, "toString", "()Ljava/lang/String;", &[])?.l()?;
            let s = env.auto_local(s);
            integer(env, &s)?
        } else {
            if !env.is_instance_of(&*v, "java/lang/Integer")? {
                let cls = env.find_class("java/lang/Integer")?;
                env.call_method(
                    &cls,
                    "cast",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&*v).into()],
                )?;
            }
            invoke!(env, &*v, "intValue", "()I", &[])?.i()?
        };
        if let Some(slot) = result.get_mut(i as usize) {
            *slot = x;
        } else if !strings {
            break;
        }
    }
    if len > 4 {
        return Err(Failure(
            3,
            "java.lang.ArrayIndexOutOfBoundsException: Index 4 out of bounds for length 4".into(),
        ));
    }
    Ok(result)
}

pub fn getStrandCounts(env: &mut JNIEnv, g: &JObject) -> HtsResult<[i32; 4]> {
    env.with_local_frame(12,|env|{
 let key=string_key(env,STRAND_BIAS_BY_SAMPLE_KEY)?;
 let value=invoke!(env,g,"getAnyAttribute","(Ljava/lang/String;)Ljava/lang/Object;",&[(&key).into()])?.l()?;
 if value.is_null(){return Err(Failure(3,"java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null".into()));}
 encodeSBBS(env,&value)
 })
}

pub fn passesMinimumThreshold(data: [i32; 4], minCount: i32) -> bool {
    data.into_iter().fold(0, i32::wrapping_add) > minCount
}

pub fn getTableFromSamples(
    env: &mut JNIEnv,
    genotypes: &JObject,
    minCount: i32,
) -> HtsResult<Option<[i32; 4]>> {
    if genotypes.is_null() {
        return Ok(None);
    }
    env.with_local_frame(8, |env| {
        let key = string_key(env, STRAND_BIAS_BY_SAMPLE_KEY)?;
        let it = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut found = false;
        let mut totals = [0_i32; 4];
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            let gt = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let gt = env.auto_local(gt);
            if !invoke!(
                env,
                &*gt,
                "hasAnyAttribute",
                "(Ljava/lang/String;)Z",
                &[(&key).into()]
            )?
            .z()?
            {
                continue;
            }
            found = true;
            let data = getStrandCounts(env, &gt)?;
            if passesMinimumThreshold(data, minCount) {
                for (sum, count) in totals.iter_mut().zip(data) {
                    *sum = sum.wrapping_add(count);
                }
            }
        }
        Ok(found.then_some(totals))
    })
}

impl StrandBiasTest {
    pub(crate) fn key(self) -> &'static str {
        match self {
            Self::FisherStrand => FISHER_STRAND_KEY,
            Self::StrandOddsRatio => STRAND_ODDS_RATIO_KEY,
        }
    }
    pub(crate) fn calculate(self, env: &mut JNIEnv, table: [i32; 4]) -> HtsResult<f64> {
        Ok(match self {
            Self::FisherStrand => crate::fisher_strand::phredForTable(env, table)?,
            Self::StrandOddsRatio => crate::strand_odds_ratio::calculateSOR(env, table)?,
        })
    }

    pub fn annotate<'j>(self, env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(16, |env| {
            crate::utils::nonNull(vc)?;
            if invoke!(env, vc, "isVariant", "()Z", &[])?.z()?
                && invoke!(env, vc, "hasGenotypes", "()Z", &[])?.z()?
            {
                let gs = invoke!(
                    env,
                    vc,
                    "getGenotypes",
                    "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                    &[]
                )?
                .l()?;
                let minCount = match self {
                    Self::FisherStrand => 2,
                    Self::StrandOddsRatio => 0,
                };
                // A single scan detects absence of SB independently of the per-sample threshold.
                if let Some(table) = getTableFromSamples(env, &gs, minCount)? {
                    let value = self.calculate(env, table)?;
                    return crate::annotation_utils::formatInfoResult(
                        env,
                        self.key(),
                        value,
                        "%.3f",
                    );
                }
            }
            Ok(empty_map(env)?)
        })
    }
}
