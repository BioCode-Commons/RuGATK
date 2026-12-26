#![allow(non_snake_case)]
use crate::{
    depth_evidence::DepthEvidence,
    failure::{Failure, HtsResult},
    feature_output_codec::DepthSink,
    feature_output_codec_finder,
    feature_output_stream::FeatureOutputStream,
    feature_sink::FeatureSink,
    feature_walker::{DrivingType, FeatureWalker},
    simple_count::SimpleCount,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::IOPath;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const COUNTS_FILE_PATH_ARG_FULL_NAME: &str = "counts-filename";
const SAMPLE_NAME_ARG_FULL_NAME: &str = "sample-name";
const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new("compression-level", "", false, false),
    Spec::new(COUNTS_FILE_PATH_ARG_FULL_NAME, "F", false, false)
        .required()
        .taggable(),
    Spec::new(SAMPLE_NAME_ARG_FULL_NAME, "n", false, false),
];

fn onTraversalStart(
    w: &FeatureWalker,
    args: &ParsedArguments,
) -> HtsResult<FeatureOutputStream<DepthEvidence>> {
    let dest = w.output()?;
    let codec = feature_output_codec_finder::find(dest.getRawInputString())?;
    if codec.getFeatureType() != "DepthEvidence" {
        return Err(user(format!(
            "Bad input: {} is not a valid format for DepthEvidence",
            dest.getURIString()
        )));
    }
    let sample = args.get(SAMPLE_NAME_ARG_FULL_NAME)
        .or_else(|| w.header.getSampleNames().first().map(String::as_str))
        .ok_or_else(|| user("Bad input: Sample name is not provided and the input file header does not contain sample name.You may either provide a label for input sample (using --sample-name argument) or update input file header."))?;
    let dict = w
        .header
        .getDictionary()
        .ok_or_else(|| user("Missing count dictionary"))?;
    let sink = codec.makeSink(
        dest.toPath().map_err(user)?,
        dict.clone(),
        &[sample.to_owned()],
        w.level,
    )?;
    // GATK 4.7.0.0 casts the sink after makeSink has flushed the BCI header.
    // Conversion to BCI therefore fails, unlike CondenseDepthEvidence.
    let DepthSink::Text(output) = sink else {
        return Err(Failure(3, "java.lang.ClassCastException: class org.broadinstitute.hellbender.utils.io.BlockCompressedIntervalStream$Writer cannot be cast to class org.broadinstitute.hellbender.utils.io.FeatureOutputStream (org.broadinstitute.hellbender.utils.io.BlockCompressedIntervalStream$Writer and org.broadinstitute.hellbender.utils.io.FeatureOutputStream are in unnamed module of loader 'app')".into()));
    };
    Ok(output)
}
fn apply(
    feature: SimpleCount,
    record: &mut DepthEvidence,
    output: &mut FeatureOutputStream<DepthEvidence>,
) -> HtsResult<()> {
    record.setSingleCount(
        feature.getContig(),
        feature.getStart(),
        feature.getEnd(),
        feature.getCount(),
    );
    output.writeRef(record)
}
fn run(mut walker: FeatureWalker, args: &ParsedArguments) -> HtsResult<()> {
    let mut output = onTraversalStart(&walker, args)?;
    // The index stores coordinates and offsets only. The encoder completes
    // synchronously, so its single-sample record can be reused on the next row.
    let mut record = DepthEvidence::new(String::new(), 0, 0, Vec::with_capacity(1));
    walker.traverseCounts(|feature| apply(feature, &mut record, &mut output))?;
    output.close()
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(FeatureWalker::instanceMain(
        args,
        FIELDS,
        COUNTS_FILE_PATH_ARG_FULL_NAME,
        DrivingType::SimpleCount,
        run,
    ))
}
