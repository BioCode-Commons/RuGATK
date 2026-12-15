//! Sample stratification for an alignment context at one locus.
#![allow(non_snake_case)]
use crate::{
    read_pileup::{ReadPileup, SamplePileup, SampleRead},
    reference_types::HtsResult,
};
use jni::JNIEnv;
use std::borrow::Cow;

/// A known single sample bypasses read-group inspection. Otherwise, the
/// LinkedHashMap in AlignmentContext preserves ReadPileup's entry order.
pub fn splitContextBySampleName<'a, R: SampleRead + ?Sized>(
    env: &mut JNIEnv,
    pileup: &ReadPileup<'a, R>,
    assumedSingleSample: Option<&'a str>,
) -> HtsResult<Vec<SamplePileup<'a, R>>> {
    if let Some(name) = assumedSingleSample {
        return Ok(vec![SamplePileup {
            name,
            elements: Cow::Borrowed(pileup.elements()),
        }]);
    }
    let mut groups = pileup.splitBySample(env, None)?;
    groups.retain(|group| !group.elements.is_empty());
    Ok(groups)
}
