//! FORMAT/AD for each called genotype. The pinned JDK stream performs the
//! callbacks on each real BestAllele in the original order.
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
    use crate::reference_types::Failure;
    if builder.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: gb is null".into(),
        ));
    }
    if vc.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: vc is null".into(),
        ));
    }
    // The Java guard evaluates isCalled before checking for missing
    // likelihoods. Lazy genotypes may throw during that access.
    if !gt.is_null() {
        crate::instance_method::invoke!(env, gt, "isCalled", "()Z", &[])?;
    }
    Ok(())
}
