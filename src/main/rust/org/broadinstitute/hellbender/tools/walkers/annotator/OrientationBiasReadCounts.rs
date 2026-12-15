//! Count informative fragments in F1R2 and F2R1 orientation.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::{bestAllelesBreakingTies, SampleLikelihoods},
    depth_per_allele_by_sample::{putCounts, validateInputs},
    gatk_vcf_constants::{F1R2_KEY, F2R1_KEY},
    instance_method::invoke,
    per_allele_annotation::{isUsableRead, Read},
    read_utils::{getReadBaseQualityAtReferenceCoordinate, isF2R1},
    reference_types::{Failure, HtsResult},
};
use jni::{objects::JObject, JNIEnv};

const MINIMUM_BASE_QUALITY: i8 = 20;

/// Only the first read contributes. Either mate describes the same fragment
/// orientation, even when both reads overlap the variant.
pub struct FirstRead<'a> {
    pub read: Read<'a>,
    pub reverse: bool,
    pub first_of_pair: bool,
}

pub fn getKeyNames() -> [&'static str; 2] {
    [F1R2_KEY, F2R1_KEY]
}

pub fn annotate(
    env: &mut JNIEnv,
    vc: &JObject,
    gt: &JObject,
    gb: &JObject,
    fragmentLikelihoods: Option<&SampleLikelihoods>,
    first_reads: &[FirstRead],
) -> HtsResult<()> {
    validateInputs(vc, gb)?;
    if gt.is_null() {
        return Ok(());
    }
    let Some(lh) = fragmentLikelihoods else {
        return Ok(());
    };
    env.with_local_frame(24, |env| -> HtsResult<()> {
        lh.validateSample(env, gt)?;
        if first_reads.len() != lh.matrix.evidenceCount() as usize {
            return Err(Failure(3, "fragment count differs from likelihood matrix width".into()));
        }
        let reference = invoke!(env, vc, "getReference", "()Lhtsjdk/variant/variantcontext/Allele;", &[])?.l()?;
        let index = invoke!(env, lh.alleles, "indexOf", "(Ljava/lang/Object;)I", &[(&reference).into()])?.i()?;
        let best = bestAllelesBreakingTies(env, lh.matrix, usize::try_from(index).ok(), lh.natural_log)?;
        let mut counts = vec![[0i32; 2]; lh.matrix.numberOfAlleles() as usize];
        let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
        for (ba, fragment) in best.zip(first_reads) {
            let r = &fragment.read;
            if !ba.isInformative() || !isUsableRead(r) {
                continue;
            }
            let quality = getReadBaseQualityAtReferenceCoordinate(
                r.start, r.end, r.cigar, r.qualities, start,
            )?.unwrap_or(0);
            if quality >= MINIMUM_BASE_QUALITY {
                if let Some(allele) = ba.allele {
                    let strand = usize::from(isF2R1(fragment.reverse, fragment.first_of_pair));
                    counts[allele][strand] += 1;
                }
            }
        }

        let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
        let n = invoke!(env, &alleles, "size", "()I", &[])?.i()?;
        let mut f1r2 = Vec::with_capacity(n as usize);
        let mut f2r1 = Vec::with_capacity(n as usize);
        for i in 0..n {
            let allele = invoke!(env, &alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
            let allele = env.auto_local(allele);
            let row = invoke!(env, lh.alleles, "indexOf", "(Ljava/lang/Object;)I", &[(&*allele).into()])?.i()?;
            let c = counts.get(row as usize).ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            f1r2.push(c[0]);
            f2r1.push(c[1]);
        }
        putCounts(env, gb, F1R2_KEY, &f1r2)?;
        putCounts(env, gb, F2R1_KEY, &f2r1)
    })
}
