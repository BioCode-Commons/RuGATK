//! FORMAT/AD from sample-specific allele likelihoods.
#![allow(non_snake_case)]

pub const fn getKeyNames() -> &'static str {
    "AD"
}

/// The JVM call site checks each argument in order and only asks a present
/// genotype whether it is called. Both validation calls precede these guards.
pub const fn annotate(genotype_present: bool, called: bool, likelihoods_present: bool) -> bool {
    genotype_present && called && likelihoods_present
}

pub const INITIAL_DEPTH: i32 = 0;
pub const REFERENCE_SLOT: i32 = 0;

/// Map.compute calls this only for an informative best allele. Unboxing the
/// previous count and reboxing its successor use the original JDK methods.
pub fn countInformativeAllele(previous: i32) -> i32 {
    previous.wrapping_add(1)
}

/// The caller obtains the current variant allele count for every iteration.
/// The first output slot always belongs to the reference. A zero result ends
/// the loop. The alternate index starts at zero and cannot advance to MAX.
pub fn alternateSlot(alternate_index: i32, allele_count: i32) -> i32 {
    if alternate_index < allele_count.wrapping_sub(1) {
        alternate_index.wrapping_add(1)
    } else {
        REFERENCE_SLOT
    }
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn annotateWithoutLikelihoods(
    env: &mut jni::JNIEnv,
    vc: &jni::objects::JObject,
    gt: &jni::objects::JObject,
    builder: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<()> {
    validateInputs(vc, builder)?;
    // The Java guard evaluates isCalled before checking for missing
    // likelihoods. Lazy genotypes may throw during that access.
    if !gt.is_null() {
        crate::instance_method::invoke!(env, gt, "isCalled", "()Z", &[])?;
    }
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
mod depth {
    use super::{countInformativeAllele, INITIAL_DEPTH};
    use crate::{
        allele_likelihoods::{bestAllelesBreakingTies, SampleLikelihoods},
        instance_method::invoke,
        likelihood_matrix::LikelihoodMatrix,
        reference_types::{text, Failure, HtsResult},
    };
    use jni::{objects::JObject, JNIEnv};

    pub(crate) fn validateInputs(vc: &JObject, gb: &JObject) -> HtsResult<()> {
        if gb.is_null() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: gb is null".into()));
        }
        if vc.is_null() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: vc is null".into()));
        }
        Ok(())
    }

    pub(crate) fn putCounts(
        env: &mut JNIEnv,
        builder: &JObject,
        key: &str,
        counts: &[i32],
    ) -> HtsResult<()> {
        let arr = env.new_int_array(counts.len() as i32)?;
        env.set_int_array_region(&arr, 0, counts)?;
        let key = env.new_string(key)?;
        invoke!(
            env, builder, "attribute",
            "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&key).into(), (&arr).into()]
        )?;
        Ok(())
    }

    pub(crate) struct Subset<'a> {
        pub rows: Vec<&'a [f64]>,
        pub slots: Vec<usize>,
        pub reference: Option<usize>,
    }

    /// The singleton map used by AD and FAD takes the maximum of just one
    /// likelihood per selected allele. Borrow the corresponding row as-is.
    /// HashMap key order affects ties, so let the JDK order HTSJDK alleles.
    pub(crate) fn subsetRows<'a>(
        env: &mut JNIEnv,
        alleles: &JObject,
        lh: &SampleLikelihoods<'a, '_>,
        n: i32,
    ) -> HtsResult<Subset<'a>> {
        let map = env.new_object("java/util/HashMap", "()V", &[])?;
        for i in 0..n {
            env.with_local_frame(4, |env| -> HtsResult<()> {
                let allele = invoke!(env, alleles, "get", "(I)Ljava/lang/Object;", &[i.into()])?.l()?;
                let index = env.call_static_method("java/lang/Integer", "valueOf", "(I)Ljava/lang/Integer;", &[i.into()])?.l()?;
                invoke!(env, &map, "put", "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;", &[(&allele).into(), (&index).into()])?;
                Ok(())
            })?;
        }
        let entries = invoke!(env, &map, "entrySet", "()Ljava/util/Set;", &[])?.l()?;
        let it = invoke!(env, &entries, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let mut rows = Vec::with_capacity(n as usize);
        let mut slots = Vec::with_capacity(n as usize);
        let mut reference = None;
        while invoke!(env, &it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(6, |env| -> HtsResult<()> {
                let entry = invoke!(env, &it, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let key = invoke!(env, &entry, "getKey", "()Ljava/lang/Object;", &[])?.l()?;
                let value = invoke!(env, &entry, "getValue", "()Ljava/lang/Object;", &[])?.l()?;
                let row = invoke!(env, lh.alleles, "indexOf", "(Ljava/lang/Object;)I", &[(&key).into()])?.i()?;
                if invoke!(env, &key, "isReference", "()Z", &[])?.z()? {
                    reference = Some(rows.len());
                }
                rows.push(*lh.matrix.rows().get(row as usize).ok_or("missing allele likelihood row")?);
                slots.push(invoke!(env, &value, "intValue", "()I", &[])?.i()? as usize);
                Ok(())
            })?;
        }
        Ok(Subset { rows, slots, reference })
    }

    pub fn annotateWithLikelihoods(
        env: &mut JNIEnv,
        vc: &JObject,
        gt: &JObject,
        lh: &SampleLikelihoods,
    ) -> HtsResult<Vec<i32>> {
        env.with_local_frame(32, |env| {
            let alleles = invoke!(env, vc, "getAlleles", "()Ljava/util/List;", &[])?.l()?;
            let n = invoke!(env, &alleles, "size", "()I", &[])?.i()?;
            if !invoke!(env, lh.alleles, "containsAll", "(Ljava/util/Collection;)Z", &[(&alleles).into()])?.z()? {
                let selected = text(env, &alleles, "toString")?;
                let available = text(env, lh.alleles, "toString")?;
                return Err(Failure(3, format!(
                    "java.lang.IllegalArgumentException: VC alleles {selected} not a  subset of AlleleLikelihoods alleles {available}"
                )));
            }
            let Subset { rows, slots, reference } = subsetRows(env, &alleles, lh, n)?;
            let subset = LikelihoodMatrix::new(&rows, lh.matrix.evidenceCount())?;
            lh.validateSample(env, gt)?;
            let mut counts = vec![INITIAL_DEPTH; n as usize];
            for ba in bestAllelesBreakingTies(env, subset, reference, lh.natural_log)? {
                if ba.isInformative() {
                    if let Some(index) = ba.allele {
                        let count = &mut counts[slots[index]];
                        *count = countInformativeAllele(*count);
                    }
                }
            }
            Ok(counts)
        })
    }

    pub fn annotateSample(
        env: &mut JNIEnv,
        vc: &JObject,
        gt: &JObject,
        builder: &JObject,
        likelihoods: Option<&SampleLikelihoods>,
    ) -> HtsResult<()> {
        validateInputs(vc, builder)?;
        if gt.is_null() || !invoke!(env, gt, "isCalled", "()Z", &[])?.z()? {
            return Ok(());
        }
        if let Some(lh) = likelihoods {
            let counts = annotateWithLikelihoods(env, vc, gt, lh)?;
            env.with_local_frame(4, |env| -> HtsResult<()> {
                let ad = env.new_int_array(counts.len() as i32)?;
                env.set_int_array_region(&ad, 0, &counts)?;
                invoke!(env, builder, "AD", "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;", &[(&ad).into()])?;
                Ok(())
            })?;
        }
        Ok(())
    }
}

#[cfg(feature = "htsjdk-jni")]
pub use depth::{annotateSample, annotateWithLikelihoods};
#[cfg(feature = "htsjdk-jni")]
pub(crate) use depth::{putCounts, subsetRows, validateInputs};
