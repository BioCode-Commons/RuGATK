//! Interval and breakpoint evaluation against a truth interval tree.
//! The two rates are computed as Java floats, including the empty-set NaN.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    sv_interval::SVInterval,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype,
    sv_vcf_reader::{readBreakpointsFromTruthVCF, LabeledSVIntervalTree},
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_jdk::java::lang::{double::floatToString, math::round_f64};
use std::collections::BTreeMap;

fn logRates<T>(
    label: &str,
    candidates: &LabeledSVIntervalTree<T>,
    nCandidates: usize,
    trueBreakpoints: &LabeledSVIntervalTree<String>,
    mut localLogger: impl FnMut(String),
) {
    let mut log = |kind: &str, rate: f32, size: usize| {
        // Math.round receives the product rounded to float. Widen only
        // after multiplication so a neighboring half-integer stays exact.
        let count = i32::try_from(round_f64(f64::from(rate * size as f32))).unwrap_or(i32::MAX);
        localLogger(format!(
            "{label} false {kind} rate = {} ({count}/{size})",
            floatToString(rate)
        ));
    };
    log(
        "positive",
        1.0f32 - candidates.overlapFraction(trueBreakpoints),
        nCandidates,
    );
    log(
        "negative",
        1.0f32 - trueBreakpoints.overlapFraction(candidates),
        trueBreakpoints.size(),
    );
}

pub fn evaluateIntervalsAgainstTruth(
    assembledIntervals: &[SVInterval],
    trueBreakpoints: &LabeledSVIntervalTree<String>,
    localLogger: impl FnMut(String),
) {
    let mut intervals = BTreeMap::new();
    for (idx, &interval) in assembledIntervals.iter().enumerate() {
        intervals.insert(interval, idx);
    }
    // The overlap fraction uses distinct tree keys. The reported total
    // retains duplicate observations, as in SvDiscoveryUtils.
    let tree = LabeledSVIntervalTree::new(intervals);
    logRates(
        "Interval",
        &tree,
        assembledIntervals.len(),
        trueBreakpoints,
        localLogger,
    );
}

pub fn evaluateNarlsAgainstTruth<T>(
    narlyBreakpoints: &LabeledSVIntervalTree<T>,
    trueBreakpoints: &LabeledSVIntervalTree<String>,
    localLogger: impl FnMut(String),
) {
    logRates(
        "Breakpoint",
        narlyBreakpoints,
        narlyBreakpoints.size(),
        trueBreakpoints,
        localLogger,
    );
}

pub fn evaluateIntervalsAndNarls<'a>(
    assembledIntervals: Option<&[SVInterval]>,
    narls: impl IntoIterator<Item = &'a NovelAdjacencyAndAltHaplotype>,
    referenceSequenceDictionary: &SAMSequenceDictionary,
    truthVCF: Option<&str>,
    truthIntervalPadding: i32,
    mut toolLogger: impl FnMut(String),
) -> HtsResult<()> {
    let Some(truth) = truthVCF else { return Ok(()) };
    let trueBreakpoints =
        readBreakpointsFromTruthVCF(truth, referenceSequenceDictionary, truthIntervalPadding)?;
    if let Some(intervals) = assembledIntervals {
        evaluateIntervalsAgainstTruth(intervals, &trueBreakpoints, &mut toolLogger);
    }
    let narlyBreakpoints =
        readBreakpointsFromNarls(narls, referenceSequenceDictionary, truthIntervalPadding)?;
    evaluateNarlsAgainstTruth(&narlyBreakpoints, &trueBreakpoints, toolLogger);
    Ok(())
}

fn readBreakpointsFromNarls<'a>(
    narls: impl IntoIterator<Item = &'a NovelAdjacencyAndAltHaplotype>,
    dictionary: &SAMSequenceDictionary,
    breakpointPadding: i32,
) -> HtsResult<LabeledSVIntervalTree<()>> {
    let mut breakpoints = BTreeMap::new();
    for narl in narls {
        let ambiguity = narl
            .getComplication()
            .getHomologyForwardStrandRep()
            .encode_utf16()
            .count() as i32;
        let padding = breakpointPadding.wrapping_add(ambiguity);
        for location in [
            narl.getLeftJustifiedLeftRefLoc(),
            narl.getLeftJustifiedRightRefLoc(),
        ] {
            let start = location.getStart();
            let region = SVInterval::new(
                dictionary.getSequenceIndex(location.getContig()),
                start.wrapping_sub(padding),
                start.wrapping_add(padding),
            )?;
            breakpoints.insert(region, ());
        }
    }
    Ok(LabeledSVIntervalTree::new(breakpoints))
}
