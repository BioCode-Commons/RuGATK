//! GATK canonical matching of paired breakpoints. The three parameter
//! factories used for concordance all require both overlap and proximity.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, gatksv_vcf_constants::StructuralVariantAnnotationType as Type,
    sv_call_record::ActiveCall as Call,
    sv_cluster_arguments::SVClusterEngineArgumentsCollection as Args,
    sv_cluster_linkage::computeSampleOverlap,
    sv_clustering_parameters::ClusteringParameters as Params,
};
#[derive(Clone, Copy, Default)]
pub(crate) struct CanonicalLinkageResult {
    pub(crate) reciprocalOverlap: Option<f64>,
    pub(crate) sizeSimilarity: Option<f64>,
    pub(crate) breakpointDistance1: Option<i32>,
    pub(crate) breakpointDistance2: Option<i32>,
}
fn getLength(v: &Call, fallback: i32) -> i32 {
    if v.svType == Type::BND {
        if v.isIntrachromosomal() {
            (v.positionB - v.site.getStart()).max(1)
        } else {
            0
        }
    } else {
        v.length.unwrap_or(fallback).max(1)
    }
}
pub(crate) fn getMaxClusterableStartingPosition(v: &Call, args: &Args, contigLength: i32) -> i32 {
    let maximum = |params: Params| {
        let start = v.site.getStart();
        let window = start.wrapping_add(params.window).min(contigLength);
        if !v.isIntrachromosomal() {
            return window;
        }
        let byOverlap =
            (start as f64 + (1.0 - params.reciprocalOverlap) * getLength(v, 50) as f64) as i32;
        window.min(byOverlap)
    };
    maximum(if v.depthOnly { args.depth } else { args.pesr }).max(maximum(args.mixed))
}
fn computeReciprocalOverlap(x: i32, y: i32, n: i32, m: i32) -> f64 {
    let stop = (i64::from(x) + i64::from(n)).min(i64::from(y) + i64::from(m));
    (stop - i64::from(x.max(y))).max(0) as f64 / n.max(m) as f64
}
fn computeSizeSimilarity(n: i32, m: i32) -> f64 {
    n.min(m) as f64 / n.max(m) as f64
}
fn testComplexIntervals(a: &Call, b: &Call, p: Params) -> bool {
    if a.intervals.len() != b.intervals.len() {
        return false;
    }
    a.intervals
        .iter()
        .zip(&b.intervals)
        .all(|((ax, x, _), (by, y, _))| {
            if ax != by
                || x.getContig() != y.getContig()
                || (x.getStart() - y.getStart()).abs() > p.window
                || (x.getEnd() - y.getEnd()).abs() > p.window
            {
                return false;
            }
            let n = x.getEnd() - x.getStart() + 1;
            let m = y.getEnd() - y.getStart() + 1;
            computeReciprocalOverlap(x.getStart(), y.getStart(), n, m) >= p.reciprocalOverlap
                && computeSizeSimilarity(n, m) >= p.sizeSimilarity
        })
}
pub(crate) fn areClusterable(
    a: &Call,
    b: &Call,
    args: &Args,
) -> HtsResult<Option<CanonicalLinkageResult>> {
    areClusterableWithMode(a, b, args, false)
}
pub(crate) fn areClusterableWithMode(
    a: &Call,
    b: &Call,
    args: &Args,
    clusterDelWithDup: bool,
) -> HtsResult<Option<CanonicalLinkageResult>> {
    let isSimple = |t| matches!(t, Type::CNV | Type::DEL | Type::DUP);
    if !(a.svType == b.svType && a.subtype == b.subtype
        || isSimple(a.svType)
            && isSimple(b.svType)
            && (clusterDelWithDup || a.svType == Type::CNV || b.svType == Type::CNV))
    {
        return Ok(None);
    }
    if matches!(a.svType, Type::INV | Type::BND)
        && a.strands.is_some()
        && b.strands.is_some()
        && a.strands != b.strands
    {
        return Ok(None);
    }
    if a.site.getContig() != b.site.getContig() || a.contigB != b.contigB {
        return Ok(None);
    }
    let p = if a.depthOnly != b.depthOnly {
        args.mixed
    } else if a.depthOnly {
        args.depth
    } else {
        args.pesr
    };
    let d1 = (a.site.getStart() - b.site.getStart()).abs();
    let d2 = (a.positionB - b.positionB).abs();
    if d1 > p.window || d2 > p.window {
        return Ok(None);
    }
    let result = if a.svType == Type::CPX {
        if !testComplexIntervals(a, b, p) {
            return Ok(None);
        }
        CanonicalLinkageResult::default()
    } else {
        let (overlap, similarity) = if a.isIntrachromosomal() {
            let overlap = computeReciprocalOverlap(
                a.site.getStart(),
                b.site.getStart(),
                getLength(a, 50),
                getLength(b, 50),
            );
            let size = computeSizeSimilarity(getLength(a, 1), getLength(b, 1));
            if overlap < p.reciprocalOverlap || size < p.sizeSimilarity {
                return Ok(None);
            }
            (Some(overlap), Some(size))
        } else {
            (None, None)
        };
        CanonicalLinkageResult {
            reciprocalOverlap: overlap,
            sizeSimilarity: similarity,
            breakpointDistance1: Some(d1),
            breakpointDistance2: Some(d2),
        }
    };
    if p.sampleOverlap > 0.0
        && computeSampleOverlap(a, b)?.is_some_and(|value| value < p.sampleOverlap)
    {
        return Ok(None);
    }
    Ok(Some(result))
}
