//! Disqualification thresholds for reads carrying HMM_BASE_QUALITIES_TAG.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    failure::HtsResult,
    pairhmm_likelihood_calculation_engine::{ReadLikelihoodOptions, HMM_BASE_QUALITIES_TAG},
    queryname_sam::exception,
    read_likelihood_calculation_engine::{
        log10MinTrueLikelihood, DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE,
    },
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{double, math::sqrt};

pub fn calculateLog10DynamicReadQualThreshold(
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
    let threshold = sumMean + dynamicReadQualConstant * sqrt(sumVariance);
    if !(threshold >= 0.0) {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!(
                "qual must be >= 0.0 but got {}",
                double::toString(threshold)
            ),
        ));
    }
    Ok(threshold * -0.1)
}

pub fn daynamicLog10MinLiklihoodModel(
    baseQualities: &[u8],
    qualifiedReadLength: usize,
    expectedErrorRatePerBase: f64,
    scale: f64,
) -> HtsResult<f64> {
    let dynamic = calculateLog10DynamicReadQualThreshold(baseQualities, scale)?;
    let standard = log10MinTrueLikelihood(qualifiedReadLength, expectedErrorRatePerBase, false);
    Ok(if dynamic < standard {
        dynamic
    } else {
        standard
    })
}

pub(crate) fn filterPoorlyModeledEvidence(
    result: &mut SampleEvidenceLikelihoods,
    reads: &[impl std::borrow::Borrow<SAMRecord>],
    options: &ReadLikelihoodOptions,
) -> HtsResult<()> {
    result.filterPoorlyModeledEvidenceForReads(Some(reads), |i| {
        let read = reads[i].borrow();
        let adjusted = read
            .getTransientAttribute(HMM_BASE_QUALITIES_TAG)
            .map(|value| {
                value.downcast::<Vec<u8>>().map_err(|_| {
                    exception(
                        "java.lang.ClassCastException",
                        "HMMQuals is not a byte array",
                    )
                })
            })
            .transpose()?;
        let n = adjusted
            .as_ref()
            .map_or_else(|| read.getReadLength() as usize, |q| q.len());
        if !options.dynamicDisqualification {
            return Ok(log10MinTrueLikelihood(
                n,
                options.expectedErrorRatePerBase,
                true,
            ));
        }
        let scores = adjusted
            .as_ref()
            .map(|q| q.as_slice())
            .unwrap_or_else(|| read.getBaseQualities().unwrap_or_default());
        daynamicLog10MinLiklihoodModel(
            scores,
            n,
            options.expectedErrorRatePerBase,
            options.readDisqualificationScale,
        )
    })
}
