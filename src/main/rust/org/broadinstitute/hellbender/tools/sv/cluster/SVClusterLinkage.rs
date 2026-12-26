#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    sv_call_record::ActiveCall as Call, sv_call_record_utils::argument,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::Genotype;
use std::collections::HashSet;
fn getCopyState(g: Option<&Genotype>, other: Option<&Genotype>) -> HtsResult<i32> {
    use crate::variant_context_getters_native::getAttributeAsInt;
    if let Some(g) = g {
        return getAttributeAsInt(g, "CN", getAttributeAsInt(g, "RD_CN", -1)?);
    }
    getAttributeAsInt(
        other.ok_or_else(|| argument("Both genotypes are null"))?,
        "ECN",
        -1,
    )
}
pub(crate) fn computeSampleOverlap(a: &Call, b: &Call) -> HtsResult<Option<f64>> {
    if a.svType == Type::CNV || b.svType == Type::CNV {
        let mut samples = HashSet::new();
        for v in [a, b] {
            for g in v.site.getGenotypes().iterator().map_err(internal)? {
                samples.insert(g.getSampleName().ok_or("Missing sample name")?);
            }
        }
        if samples.is_empty() {
            return Ok(None);
        }
        let mut matches = 0;
        for name in &samples {
            let x = a
                .site
                .getGenotype(*name)
                .map_err(internal)?
                .map(|g| g.as_ref());
            let y = b
                .site
                .getGenotype(*name)
                .map_err(internal)?
                .map(|g| g.as_ref());
            if getCopyState(x, y)? == getCopyState(y, x)? {
                matches += 1
            }
        }
        return Ok(Some(matches as f64 / samples.len() as f64));
    }
    fn carriers(c: &Call) -> HtsResult<HashSet<&str>> {
        let mut set = HashSet::new();
        for g in c.site.getGenotypes().iterator().map_err(internal)? {
            if c.isCarrier(g)? {
                set.insert(g.getSampleName().ok_or("Missing sample name")?);
            }
        }
        Ok(set)
    }
    let x = carriers(a)?;
    let y = carriers(b)?;
    let n = x.len().max(y.len());
    Ok(Some(if n == 0 {
        1.0
    } else {
        x.intersection(&y).count() as f64 / n as f64
    }))
}
