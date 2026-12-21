//! Count N bases in the active sample evidence at the variant start.
#![allow(non_snake_case)]
use crate::{
    annotation_values::{empty_map, immutableLongMap},
    gatk_vcf_constants::N_COUNT_KEY,
    instance_method::invoke,
    per_allele_annotation::{Read, Sample},
    read_utils::getReadBaseAtReferenceCoordinate,
    reference_types::HtsResult,
    sam_record_read::getBase,
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv,
};

/// Evidence indices follow the active likelihood rows after realignment.
pub struct Evidence<'a> {
    pub samples: &'a [Sample<'a>],
    pub record: &'a dyn Fn(usize, usize) -> &'a GlobalRef,
}

pub fn getKeyNames() -> [&'static str; 1] {
    [N_COUNT_KEY]
}

fn doesReadHaveN(
    env: &mut JNIEnv,
    read: &Read,
    record: &GlobalRef,
    start: i32,
) -> HtsResult<bool> {
    let base = getReadBaseAtReferenceCoordinate(read.start, read.end, read.cigar, start, |i| {
        getBase(env, record.as_obj(), i)
    })?;
    Ok(base == Some(b'N'))
}

pub fn annotate<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    likelihoods: Option<&Evidence>,
) -> HtsResult<JObject<'j>> {
    crate::utils::nonNull(vc)?;
    let Some(data) = likelihoods else {
        return Ok(empty_map(env)?);
    };
    let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
    let mut count = 0i64;
    for (s, sample) in data.samples.iter().enumerate() {
        for (i, read) in sample.evidence.iter().enumerate() {
            if doesReadHaveN(env, read, (data.record)(s, i), start)? {
                count = count.wrapping_add(1);
            }
        }
    }
    Ok(immutableLongMap(env, N_COUNT_KEY, count)?)
}
