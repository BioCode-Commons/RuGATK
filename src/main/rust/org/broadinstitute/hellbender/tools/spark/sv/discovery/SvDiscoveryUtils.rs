//! Interval and breakpoint evaluation against a truth interval tree.
//! The two rates are computed as Java floats, including the empty-set NaN.
#![allow(non_snake_case)]
use crate::{sv_interval::SVInterval,sv_vcf_reader::LabeledSVIntervalTree};
use rupicard_jdk::java::lang::{double::floatToString,math::round_f64};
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
        let count = i32::try_from(round_f64(f64::from(rate * size as f32)))
            .unwrap_or(i32::MAX);
        localLogger(format!(
            "{label} false {kind} rate = {} ({count}/{size})",floatToString(rate)
        ));
    };
    log("positive",1.0f32-candidates.overlapFraction(trueBreakpoints),nCandidates);
    log("negative",1.0f32-trueBreakpoints.overlapFraction(candidates),trueBreakpoints.size());
}

pub fn evaluateIntervalsAgainstTruth(
    assembledIntervals: &[SVInterval],
    trueBreakpoints: &LabeledSVIntervalTree<String>,
    localLogger: impl FnMut(String),
) {
    let mut intervals = BTreeMap::new();
    for (idx,&interval) in assembledIntervals.iter().enumerate() {
        intervals.insert(interval,idx);
    }
    // The overlap fraction uses distinct tree keys. The reported total
    // retains duplicate observations, as in SvDiscoveryUtils.
    let tree = LabeledSVIntervalTree::new(intervals);
    logRates("Interval",&tree,assembledIntervals.len(),trueBreakpoints,localLogger);
}

pub fn evaluateNarlsAgainstTruth<T>(
    narlyBreakpoints: &LabeledSVIntervalTree<T>,
    trueBreakpoints: &LabeledSVIntervalTree<String>,
    localLogger: impl FnMut(String),
) {
    logRates("Breakpoint",narlyBreakpoints,narlyBreakpoints.size(),trueBreakpoints,localLogger);
}

use crate::{
    failure::HtsResult,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData,
    sv_novel_adjacency::NovelAdjacencyAndAltHaplotype as Adjacency,
    sv_vcf_reader::readBreakpointsFromTruthVCF,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

#[derive(Clone, Copy)]
pub struct TruthEvaluation<'a> {
    pub vcf: &'a str,
    pub padding: i32,
}

pub fn readBreakpointsFromNarls<'a>(
    narls: impl IntoIterator<Item = &'a Adjacency>,
    dictionary: &SAMSequenceDictionary,
    padding: i32,
) -> HtsResult<LabeledSVIntervalTree<()>> {
    let mut entries = BTreeMap::new();
    for narl in narls {
        let width = padding.wrapping_add(
            narl.getComplication().getHomologyForwardStrandRep().encode_utf16().count() as i32,
        );
        for point in [narl.getLeftJustifiedLeftRefLoc(), narl.getLeftJustifiedRightRefLoc()] {
            let start = point.getStart();
            entries.insert(SVInterval::new(
                dictionary.getSequenceIndex(point.getContig()),
                start.wrapping_sub(width),
                start.wrapping_add(width),
            )?, ());
        }
    }
    Ok(LabeledSVIntervalTree::new(entries))
}

pub fn evaluateIntervalsAndNarls<'a, F>(
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    narls: impl IntoIterator<Item = &'a Adjacency>,
    truth: Option<TruthEvaluation<'_>>,
) -> HtsResult<()> {
    let Some(truth) = truth else { return Ok(()) };
    let dictionary = metadata.getReferenceData().getReferenceSequenceDictionaryBroadcast();
    let known = readBreakpointsFromTruthVCF(truth.vcf, dictionary, truth.padding)?;
    let log = |line: String| {
        if let Some(sink) = metadata.getToolLogger() {
            sink(&line);
        }
    };
    if let Some(intervals) = metadata.getSampleSpecificData().getAssembledIntervals() {
        evaluateIntervalsAgainstTruth(intervals, &known, log);
    }
    let candidates = readBreakpointsFromNarls(narls, dictionary, truth.padding)?;
    evaluateNarlsAgainstTruth(&candidates, &known, log);
    Ok(())
}
