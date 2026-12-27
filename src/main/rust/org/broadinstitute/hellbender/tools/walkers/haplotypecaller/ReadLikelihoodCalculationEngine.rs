//! Short tandem repeats used for PCR-adjusted indel penalties.
#![allow(non_snake_case)]
use crate::tandem_utils::findNumberOfRepetitions;

pub const MAX_STR_UNIT_LENGTH: usize = 8;
pub const MAX_REPEAT_LENGTH: usize = 20;

/// Return the shortest repeated motif and its capped count at a read boundary.
/// At an internal boundary the forward motif determines the backward count,
/// even if a different motif repeats on the left.
pub fn findTandemRepeatUnits(readBases: &[u8], offset: usize) -> (&[u8], usize) {
    let (left, right) = readBases.split_at(offset + 1);
    if !right.is_empty() {
        // At an internal boundary Java always returns the forward unit.
        // Its backward count is the suffix count for that very unit: if
        // the units match, Java already counted it, and otherwise Java
        // recomputes it. In the one-base fallback, both counts are one
        // when the corresponding side has no repeated unit.
        let mut unit = &right[..1];
        let mut forward = 1;
        // The first copy is the candidate itself. Only a second complete
        // copy can select this length, so longer candidates cannot win.
        for len in 1..=MAX_STR_UNIT_LENGTH.min(right.len() / 2) {
            if right[0] == right[len] && right[1..len] == right[len + 1..2 * len] {
                unit = &right[..len];
                forward = 2 + findNumberOfRepetitions(unit, &right[2 * len..], true) as usize;
                break;
            }
        }
        let backward = findNumberOfRepetitions(unit, left, false) as usize;
        return (unit, (backward + forward).min(MAX_REPEAT_LENGTH));
    }
    // At the final base there is no forward unit. Preserve the original
    // backward-only search and its shortest-motif tie break.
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
    (unit, backward.min(MAX_REPEAT_LENGTH))
}

pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;

// Upstream lookup by unsigned base quality, clamped to Q1..Q40.
// Store just the mean and variance; the quality is the one-based row index.
pub(crate) const DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE: [(f64, f64); 40] = [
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

#[cfg(feature = "htsjdk-jni")]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    pairhmm_likelihood_calculation_engine::HMM_BASE_QUALITIES_TAG, reference_types::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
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

/// The flow engines use the original read length even when dynamic filtering
/// consults a separate HMM_BASE_QUALITIES_TAG array.
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub(crate) fn filterFlowEvidence(
    env: &mut JNIEnv,
    results: &mut [SampleEvidenceLikelihoods],
    perSampleReadList: &[Vec<jni::objects::GlobalRef>],
    dynamic: bool,
    scale: f64,
    mut log10MinTrueLikelihood: impl FnMut(&mut JNIEnv, i32) -> HtsResult<f64>,
) -> HtsResult<()> {
    use crate::instance_method::invoke;
    let key = if dynamic {
        Some(env.auto_local(env.new_string(HMM_BASE_QUALITIES_TAG)?))
    } else {
        None
    };
    for (result, reads) in results.iter_mut().zip(perSampleReadList) {
        result.filterPoorlyModeledEvidence(|i| {
            env.with_local_frame(10, |env| {
                let read = reads[i].as_obj();
                let threshold = if let Some(key) = &key {
                    let adjusted = invoke!(
                        env,
                        read,
                        "getTransientAttribute",
                        "(Ljava/lang/Object;)Ljava/lang/Object;",
                        &[JValue::Object(key)]
                    )?
                    .l()?;
                    let q = if adjusted.is_null() {
                        invoke!(env, read, "getBaseQualities", "()[B", &[])?.l()?
                    } else if env.is_instance_of(&adjusted, "[B")? {
                        adjusted
                    } else {
                        return Err(crate::reference_types::Failure(
                            3,
                            "java.lang.ClassCastException: HMMQuals is not a byte array".into(),
                        ));
                    };
                    let bq = if q.is_null() {
                        Vec::new()
                    } else {
                        env.convert_byte_array(JByteArray::from(q))?
                    };
                    Some(calculateLog10DynamicReadQualThreshold(env, &bq, scale)?)
                } else {
                    None
                };
                let bases = invoke!(env, read, "getReadBases", "()[B", &[])?.l()?;
                let len = if bases.is_null() {
                    0
                } else {
                    env.get_array_length(&JByteArray::from(bases))?
                };
                let standard = log10MinTrueLikelihood(env, len)?;
                Ok(threshold.filter(|&d| d < standard).unwrap_or(standard))
            })
        })?;
    }
    Ok(())
}

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub enum ReadLikelihoodCalculationEngine<'vm> {
    PairHMM(Box<crate::pairhmm_likelihood_calculation_engine::OrdinaryPairHMM<'vm>>),
    FlowBased(
        Box<crate::flow_based_alignment_likelihood_engine::FlowBasedAlignmentLikelihoodEngine>,
    ),
    FlowBasedHMM(Box<crate::flow_based_hmm_engine::FlowBasedHMMEngine<'vm>>),
}
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
impl ReadLikelihoodCalculationEngine<'_> {
    pub fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
        match self {
            Self::PairHMM(engine) => return engine.close(env),
            Self::FlowBased(engine) => engine.close(),
            Self::FlowBasedHMM(engine) => engine.close(),
        }
        Ok(())
    }
    pub(crate) fn computeReadLikelihoods(
        &mut self,
        env: &mut JNIEnv,
        data: &crate::haplotype_caller_engine::LikelihoodInputs,
        call_site: i32,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        use crate::java_stack_trace::Site;
        if let Self::PairHMM(engine) = self {
            return data.computeReadLikelihoods(env, engine);
        }
        let assembly = &data.assembly.assemblyResult;
        if assembly.isPartiallyDeterminedList() {
            return Err(crate::reference_types::Failure(
                3,
                "Partially determined haplotypes require the PDHMM engine".into(),
            ));
        }
        self.computeReadLikelihoodsForHaplotypes(env, data, assembly.getHaplotypeList())
            .map_err(|error| {
                error.at_callers(&[
                    Site::new(
                        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReadLikelihoodCalculationEngine",
                        "computeReadLikelihoods", "ReadLikelihoodCalculationEngine.java", 60,
                    ),
                    Site::new(
                        "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine",
                        "callRegion", "HaplotypeCallerEngine.java", call_site,
                    ),
                ])
            })
    }

    pub(crate) fn computeReadLikelihoodsForHaplotypes(
        &mut self,
        env: &mut JNIEnv,
        data: &crate::haplotype_caller_engine::LikelihoodInputs,
        haplotypes: &[crate::assembly_result::SharedHaplotype],
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        let haps = haplotypes.iter().map(|h| h.borrow()).collect::<Vec<_>>();
        if let Self::PairHMM(engine) = self {
            let alleles = haps.iter().map(|h| (h.getBases(), h.isReference())).collect::<Vec<_>>();
            return engine.computeReadLikelihoods(env, &data.reads, &alleles);
        }
        let refs = haps.iter().map(|h| &**h).collect::<Vec<_>>();
        let hdr = data.assembly.assemblyResult
            .getRegionForGenotyping()
            .ok_or_else(|| crate::reference_types::Failure(3, "missing genotyping region".into()))?
            .getHeader();
        match self {
            Self::PairHMM(_) => unreachable!(),
            Self::FlowBased(engine) => engine.computeReadLikelihoods(env, &refs, hdr, &data.reads, true, true),
            Self::FlowBasedHMM(engine) => engine.computeReadLikelihoods(env, &refs, hdr, &data.reads, true, true),
        }
    }
}
