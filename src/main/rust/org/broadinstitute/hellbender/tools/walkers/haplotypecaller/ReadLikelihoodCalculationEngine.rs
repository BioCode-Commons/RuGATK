//! Short tandem repeats used for PCR-adjusted indel penalties.
#![allow(non_snake_case)]
use crate::gatk_variant_context_utils::tandem::findNumberOfRepetitions;

pub const MAX_STR_UNIT_LENGTH: usize = 8;
pub const MAX_REPEAT_LENGTH: usize = 20;

/// Return the shortest repeated motif and its capped count at a read boundary.
/// At an internal boundary the forward motif determines the backward count,
/// even if a different motif repeats on the left.
pub fn findTandemRepeatUnits(readBases: &[u8], offset: usize) -> (&[u8], usize) {
    let (left, right) = readBases.split_at(offset + 1);
    let mut unit = &left[offset..];
    let mut backward = 0;
    for len in 1..=MAX_STR_UNIT_LENGTH.min(left.len()) {
        let candidate = &left[left.len() - len..];
        backward = findNumberOfRepetitions(candidate, left, false) as usize;
        if backward > 1 {
            unit = candidate;
            break;
        }
    }
    if right.is_empty() {
        return (unit, backward.min(MAX_REPEAT_LENGTH));
    }
    let mut forward_unit = &right[..1];
    let mut forward = 0;
    for len in 1..=MAX_STR_UNIT_LENGTH.min(right.len()) {
        let candidate = &right[..len];
        forward = findNumberOfRepetitions(candidate, right, true) as usize;
        if forward > 1 {
            forward_unit = candidate;
            break;
        }
    }
    if unit != forward_unit {
        backward = findNumberOfRepetitions(forward_unit, left, false) as usize;
    }
    (forward_unit, (backward + forward).min(MAX_REPEAT_LENGTH))
}

pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;

// Upstream lookup by unsigned base quality, clamped to Q1..Q40.
// Store just the mean and variance; the quality is the one-based row index.
const DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE: [(f64, f64); 40] = [
    (5.996842844, 0.196616587),
    (5.870018422, 1.388545569),
    (5.401558531, 5.641990128),
    (4.818940919, 10.33176216),
    (4.218758304, 14.25799688),
    (3.646319832, 17.02880749),
    (3.122346753, 18.64537883),
    (2.654731979, 19.27521677),
    (2.244479156, 19.13584613),
    (1.88893867, 18.43922003),
    (1.583645342, 17.36842261),
    (1.3233807, 16.07088712),
    (1.102785365, 14.65952563),
    (0.916703025, 13.21718577),
    (0.760361881, 11.80207947),
    (0.629457387, 10.45304833),
    (0.520175654, 9.194183767),
    (0.42918208, 8.038657241),
    (0.353590663, 6.991779595),
    (0.290923699, 6.053379213),
    (0.23906788, 5.219610436),
    (0.196230431, 4.484302033),
    (0.160897421, 3.839943445),
    (0.131795374, 3.27839108),
    (0.1078567, 2.791361596),
    (0.088189063, 2.370765375),
    (0.072048567, 2.008921719),
    (0.058816518, 1.698687797),
    (0.047979438, 1.433525748),
    (0.039111985, 1.207526336),
    (0.031862437, 1.015402928),
    (0.025940415, 0.852465956),
    (0.021106532, 0.714585285),
    (0.017163711, 0.598145851),
    (0.013949904, 0.500000349),
    (0.011332027, 0.41742159),
    (0.009200898, 0.348056286),
    (0.007467036, 0.289881373),
    (0.006057179, 0.241163527),
    (0.004911394, 0.200422214),
];

use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    pairhmm_likelihood_calculation_engine::HMM_BASE_QUALITIES_TAG, reference_types::HtsResult,
};
use jni::{
    objects::{JByteArray, JObject, JValue},
    JNIEnv,
};

pub fn log10MinTrueLikelihood(
    qualifiedReadLength: usize,
    maximumErrorPerBase: f64,
    capLikelihoods: bool,
) -> f64 {
    let maxErrorsForRead = (qualifiedReadLength as f64 * maximumErrorPerBase).ceil();
    let errors = if capLikelihoods && maxErrorsForRead > 2.0 {
        2.0
    } else {
        maxErrorsForRead
    };
    errors * -4.0
}

pub fn calculateLog10DynamicReadQualThreshold(
    env: &mut JNIEnv,
    baseQualities: &[u8],
    dynamicReadQualConstant: f64,
) -> HtsResult<f64> {
    let (mut sumMean, mut sumVariance) = (0.0, 0.0);
    for &bq in baseQualities {
        let (mean, variance) =
            DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE[usize::from(bq.clamp(1, 40)) - 1];
        sumMean += mean;
        sumVariance += variance;
    }
    let sd = env
        .call_static_method(
            "java/lang/Math",
            "sqrt",
            "(D)D",
            &[JValue::Double(sumVariance)],
        )?
        .d()?;
    Ok(crate::quality_utils::qualToErrorProbLog10(
        env,
        sumMean + dynamicReadQualConstant * sd,
    )?)
}

pub fn daynamicLog10MinLiklihoodModel(
    env: &mut JNIEnv,
    baseQualities: &[u8],
    qualifiedReadLength: usize,
    expectedErrorRatePerBase: f64,
    scale: f64,
) -> HtsResult<f64> {
    let dynamic = calculateLog10DynamicReadQualThreshold(env, baseQualities, scale)?;
    let standard = log10MinTrueLikelihood(qualifiedReadLength, expectedErrorRatePerBase, false);
    Ok(if dynamic < standard {
        dynamic
    } else {
        standard
    })
}

pub fn filterPoorlyModeledEvidence(
    env: &mut JNIEnv,
    result: &mut SampleEvidenceLikelihoods,
    reads: &[JObject],
    dynamicDisqualification: bool,
    expectedErrorRatePerBase: f64,
    readDisqualificationScale: f64,
) -> HtsResult<()> {
    let key = env.new_string(HMM_BASE_QUALITIES_TAG)?;
    let key = env.auto_local(key);
    result.filterPoorlyModeledEvidence(|index| {
        env.with_local_frame(12, |env| {
            let read = reads.get(index).ok_or_else(|| {
                crate::reference_types::Failure(3, "missing sample evidence".into())
            })?;
            let attr = env
                .call_method(
                    read,
                    "getTransientAttribute",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[JValue::Object(&key)],
                )?
                .l()?;
            let adjusted = !attr.is_null() && env.is_instance_of(&attr, "[B")?;
            if !attr.is_null() && !adjusted {
                return Err(crate::reference_types::Failure(
                    3,
                    "java.lang.ClassCastException: HMMQuals is not a byte array".into(),
                ));
            }
            let length = if adjusted {
                env.get_array_length(<&JByteArray>::from(&attr))? as usize
            } else {
                let bases = env.call_method(read, "getReadBases", "()[B", &[])?.l()?;
                if bases.is_null() {
                    0
                } else {
                    env.get_array_length(&JByteArray::from(bases))? as usize
                }
            };
            if !dynamicDisqualification {
                return Ok(log10MinTrueLikelihood(
                    length,
                    expectedErrorRatePerBase,
                    true,
                ));
            }
            let q = if adjusted {
                attr
            } else {
                env.call_method(read, "getBaseQualities", "()[B", &[])?
                    .l()?
            };
            let values = if q.is_null() {
                Vec::new()
            } else {
                env.convert_byte_array(JByteArray::from(q))?
            };
            daynamicLog10MinLiklihoodModel(
                env,
                &values,
                length,
                expectedErrorRatePerBase,
                readDisqualificationScale,
            )
        })
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Implementation {
    PairHMM,
    FlowBased,
    FlowBasedHMM,
}
