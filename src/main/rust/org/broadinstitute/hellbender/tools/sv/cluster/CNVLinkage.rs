//! Defragmentation linkage, with inclusive coordinates and carrier-state checks.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    sv_call_record::ActiveCall as Call, sv_cluster_linkage::computeSampleOverlap,
    sv_stratification_engine::gatk, variant_context_getters_native::getAttributeAsInt,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Genotype;
use std::collections::HashMap;
pub(crate) struct CNVLinkage {
    pub(crate) bins: Option<crate::binned_cnv_linkage::BinnedCNVLinkage>,
    pub(crate) paddingFraction: f64,
    pub(crate) minSampleOverlap: f64,
}
fn simple(call: &Call) -> bool {
    matches!(call.svType, Type::DEL | Type::DUP | Type::CNV)
}
fn carriers(c: &Call) -> HtsResult<HashMap<&str, &Genotype>> {
    let mut result = HashMap::new();
    for g in c.site.getGenotypes().iterator().map_err(internal)? {
        if c.isCarrier(g)? {
            result.insert(g.getSampleName().ok_or("Missing sample name")?, g.as_ref());
        }
    }
    Ok(result)
}
impl CNVLinkage {
    pub(crate) fn getMaxClusterableStartingPosition(&self, c: &Call, length: i32) -> i32 {
        if self.bins.is_some() {
            return length;
        }
        if !simple(c) {
            return 0;
        }
        let p = self.paddingFraction;
        let maxStart = (f64::from(c.positionB)
            + p * f64::from(c.length.unwrap_or(0).wrapping_add(length)))
            / (1.0 + p);
        (maxStart.floor() as i32).min(length)
    }
    fn getPaddedRecordInterval(&self, c: &Call, length: i32) -> (i32, i32) {
        let pad = (self.paddingFraction * f64::from(c.positionB - c.site.getStart() + 1)) as i32;
        (
            c.site.getStart().saturating_sub(pad).max(1),
            c.positionB.saturating_add(pad).min(length),
        )
    }
    pub(crate) fn areClusterable(&self, a: &Call, b: &Call, length: i32) -> HtsResult<bool> {
        if !a.depthOnly || !b.depthOnly || !simple(a) || !simple(b) {
            return Ok(false);
        }
        if !a.isIntrachromosomal() {
            return Err(gatk("Variant A is a CNV but interchromosomal"));
        }
        if !b.isIntrachromosomal() {
            return Err(gatk("Variant B is a CNV but interchromosomal"));
        }
        if a.svType != b.svType || a.site.getContig() != b.site.getContig() {
            return Ok(false);
        }
        let (x, y) = if let Some(bins) = &self.bins {
            (
                bins.getPaddedRecordInterval(a, length, self.paddingFraction)?,
                bins.getPaddedRecordInterval(b, length, self.paddingFraction)?,
            )
        } else {
            (
                self.getPaddedRecordInterval(a, length),
                self.getPaddedRecordInterval(b, length),
            )
        };
        if x.0 > y.1 || y.0 > x.1 {
            return Ok(false);
        }
        if self.minSampleOverlap > 0.0
            && computeSampleOverlap(a, b)?.is_some_and(|s| s < self.minSampleOverlap)
        {
            return Ok(false);
        }
        let left = carriers(a)?;
        let right = carriers(b)?;
        if left.len() == 1 && right.len() == 1 {
            let (name, x) = left.into_iter().next().expect("one carrier");
            if let Some(y) = right.get(name) {
                if x.hasExtendedAttribute("CN") && y.hasExtendedAttribute("CN") {
                    return Ok(x.getPloidy().wrapping_sub(getAttributeAsInt(x, "CN", 0)?)
                        == y.getPloidy().wrapping_sub(getAttributeAsInt(y, "CN", 0)?));
                }
                let sorted = |g: &Genotype| {
                    let mut alleles = g.getAlleles().to_vec();
                    alleles
                        .sort_by_key(|v| v.getDisplayString().encode_utf16().collect::<Vec<_>>());
                    alleles
                };
                return Ok(sorted(x) == sorted(y));
            }
        }
        Ok(true)
    }
}
