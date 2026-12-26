#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{illegalArgument, integer},
    depth_evidence::DepthEvidence,
    failure::HtsResult,
    feature_output_codec::DepthSink,
    feature_output_codec_finder,
    feature_sink::FeatureSink,
    feature_walker::{DrivingType, FeatureWalker},
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::IOPath;
use ruhtsjdk::htsjdk::samtools::util::Locatable;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const INPUT_ARGNAME: &str = "depth-evidence";
const MAX_INTERVAL_SIZE_ARGNAME: &str = "max-interval-size";
const MIN_INTERVAL_SIZE_ARGNAME: &str = "min-interval-size";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("compression-level", "", false, false),
    Spec::new(INPUT_ARGNAME, "F", false, false).required(),
    Spec::new(MAX_INTERVAL_SIZE_ARGNAME, "", false, false),
    Spec::new(MIN_INTERVAL_SIZE_ARGNAME, "", false, false),
];
struct CondenseDepthEvidence {
    minIntervalLength: i32,
    maxIntervalLength: i32,
    accumulator: Option<DepthEvidence>,
    outputSink: DepthSink,
}
impl CondenseDepthEvidence {
    fn onTraversalStart(w: &FeatureWalker, args: &ParsedArguments) -> HtsResult<Self> {
        let minIntervalLength = integer(args, MIN_INTERVAL_SIZE_ARGNAME, 0)?;
        let maxIntervalLength = integer(args, MAX_INTERVAL_SIZE_ARGNAME, 1000)?;
        if minIntervalLength > maxIntervalLength {
            return Err(user(
                "Minimum interval length exceeds maximum interval length.",
            ));
        }
        let dest = w.output()?;
        let codec = feature_output_codec_finder::find(dest.getRawInputString())?;
        if codec.getFeatureType() != "DepthEvidence" {
            return Err(user(format!("Output file {} implies Feature subtype {}, but this tool expects to write DepthEvidence.", dest.getRawInputString(), codec.getFeatureType())));
        }
        let dict = w
            .header
            .getDictionary()
            .or(w.dictionary.as_ref())
            .ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
        let outputSink = codec.makeSink(
            dest.toPath().map_err(user)?,
            dict.clone(),
            w.header.getSampleNames(),
            w.level,
        )?;
        Ok(Self {
            minIntervalLength,
            maxIntervalLength,
            accumulator: None,
            outputSink,
        })
    }
    fn isAdjacent(a: &DepthEvidence, b: &DepthEvidence) -> bool {
        a.getContig() == b.getContig() && a.getEnd().wrapping_add(1) == b.getStart()
    }
    fn flush(&mut self) -> HtsResult<()> {
        if let Some(ev) = self.accumulator.take() {
            if ev.getLengthOnReference() >= self.minIntervalLength {
                self.outputSink.write(ev)?;
            }
        }
        Ok(())
    }
    fn apply(&mut self, feature: DepthEvidence) -> HtsResult<()> {
        if let Some(acc) = self.accumulator.as_mut() {
            // The maximum applies before merging, so a merged interval can exceed it.
            if Self::isAdjacent(acc, &feature)
                && acc.getLengthOnReference() < self.maxIntervalLength
            {
                if acc.getCounts().len() != feature.getCounts().len() {
                    return Err(illegalArgument("Arrays must have same length"));
                }
                for (a, &b) in acc.getCountsMut().iter_mut().zip(feature.getCounts()) {
                    *a = a.wrapping_add(b);
                }
                acc.setEnd(feature.getEnd());
                return Ok(());
            }
            self.flush()?;
        }
        self.accumulator = Some(feature);
        Ok(())
    }
    fn onTraversalSuccess(mut self) -> HtsResult<()> {
        self.flush()?;
        self.outputSink.close()
    }
}
fn run(mut walker: FeatureWalker, args: &ParsedArguments) -> HtsResult<()> {
    let mut tool = CondenseDepthEvidence::onTraversalStart(&walker, args)?;
    walker.traverseDepth(|feature| tool.apply(feature))?;
    tool.onTraversalSuccess()
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(FeatureWalker::instanceMain(
        args,
        FIELDS,
        INPUT_ARGNAME,
        DrivingType::DepthEvidence,
        run,
    ))
}
