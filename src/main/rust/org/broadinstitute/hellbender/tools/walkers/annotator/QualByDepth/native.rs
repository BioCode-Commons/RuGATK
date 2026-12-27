//! QualByDepth with optional per-sample read evidence.
#![allow(non_snake_case)]
use crate::utils::GaussianSource;
use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::RAW_QUAL_APPROX_KEY,
    qual_by_depth::{self, Depth},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypesContext, VariantContext};

pub fn getDepth(genotypes: &GenotypesContext) -> HtsResult<i32> {
    getDepthWithEvidence(genotypes, |_| Ok(None))
}

fn getDepthWithEvidence(
    genotypes: &GenotypesContext,
    mut sampleEvidenceCount: impl FnMut(Option<&str>) -> HtsResult<Option<i32>>,
) -> HtsResult<i32> {
    let mut depth = Depth {
        total: 0,
        ad_restricted: 0,
    };
    for g in genotypes
        .iterator()
        .map_err(|e| Failure(3, e.to_string()))?
    {
        if !(g.isHet() || g.isHomVar()) {
            continue;
        }
        if let Some(ad) = g.getAD() {
            let total = ad.iter().copied().fold(0_i32, i32::wrapping_add);
            if total != 0 {
                depth = depth.with_ad(total, ad[0]);
                continue;
            }
        }
        if let Some(count) = sampleEvidenceCount(g.getSampleName())? {
            depth.total = Depth::with_fallback(depth.total, count);
        } else if g.hasDP() {
            depth.total = Depth::with_fallback(depth.total, g.getDP());
        }
    }
    Ok(depth.getDepth())
}

/// The caller shares one generator across QD, AS_QD and all intervals.
pub fn fixTooHighQD(qd: f64, random: &mut dyn GaussianSource) -> f64 {
    qual_by_depth::fixTooHighQD(qd)
        .unwrap_or_else(|| qual_by_depth::fix_with_gaussian(random.nextGaussian()))
}

pub fn annotate(vc: &VariantContext, random: &mut dyn GaussianSource) -> HtsResult<Option<String>> {
    annotateWithEvidence(vc, random, |_| Ok(None))
}

/// AD wins over sample evidence, which wins over FORMAT/DP. Resolve the
/// read count only for a variant genotype with absent or zero-sum AD.
pub fn annotateWithEvidence(
    vc: &VariantContext,
    random: &mut dyn GaussianSource,
    sampleEvidenceCount: impl FnMut(Option<&str>) -> HtsResult<Option<i32>>,
) -> HtsResult<Option<String>> {
    if !(vc.hasLog10PError() || vc.hasAttribute(RAW_QUAL_APPROX_KEY)) || vc.getGenotypes().isEmpty()
    {
        return Ok(None);
    }
    let depth = getDepthWithEvidence(vc.getGenotypes(), sampleEvidenceCount)?;
    if depth == 0 {
        return Ok(None);
    }
    let qual = if vc.hasLog10PError() {
        qual_by_depth::phred_qual(vc.getLog10PError())
    } else {
        let raw = vc.getAttributeAsInt(RAW_QUAL_APPROX_KEY, 0).map_err(|e| {
            if e.className() == "java.lang.NumberFormatException" {
                Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: Error at: {}:{} when parsing {RAW_QUAL_APPROX_KEY}: {e}", vc.getContig(), vc.getStart()))
            } else {
                Failure(3, format!("{}: {e}", e.className()))
            }
        })?;
        f64::from(raw)
    };
    let qd = fixTooHighQD(qual_by_depth::annotate(qual, depth), random);
    Ok(Some(formatTwoDecimals(qd)))
}
