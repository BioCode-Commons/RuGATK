//! PrintSVEvidence.java. Merging and sample selection depend on the evidence type.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::checkedTempPath,
    copy_number_argument_validation_utils::integer,
    depth_evidence_sort_merger::DepthEvidenceSortMerger,
    failure::{Failure, HtsResult},
    feature_output_codec_finder, feature_sink::FeatureSink, feature_walker,
    gkl_bgzf::{with_compression, Level}, multi_feature_walker::MultiFeatureWalker,
    queryname_sam::exception, sv_feature::SVFeature, variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("evidence-file", "F", false, true).required().taggable(),
    Spec::new("sample-names", "", false, true),
    Spec::new("output", "O", false, false).required(),
    Spec::new("compression-level", "", false, false),
    Spec::new("input", "I", false, true).taggable(),
    Spec::new("read-index", "", false, true),
    Spec::new("read-validation-stringency", "VS", false, false),
    Spec::new("use-jdk-deflater", "", true, false),
    Spec::new("use-jdk-inflater", "", true, false),
];

fn onTraversalStart(args: &ParsedArguments<'_>, level: i32) -> HtsResult<()> {
    let files = args.values("evidence-file");
    let output = args.get("output").expect("required output");
    let codec = feature_output_codec_finder::find(output)?;
    for raw in files {
        match feature_output_codec_finder::find(raw) {
            Ok(input) if input.getFeatureType() == codec.getFeatureType() => {}
            Ok(input) => return Err(user(format!(
                "Incompatible feature input {raw} produces features of type {} rather than features of type {} as dictated by the output path {output}",
                input.getFeatureType(),codec.getFeatureType()))),
            Err(_) => {
                let file = HtsPath::new(raw).map_err(user)?;
                crate::feature_manager_native::getCodecForFile(file.getURIString())?;
                let lower = raw.to_ascii_lowercase();
                let kind = if lower.ends_with(".vcf") || lower.ends_with(".vcf.gz") || lower.ends_with(".bcf") {
                    "VariantContext"
                } else if lower.ends_with(".counts.tsv") || lower.ends_with(".counts.tsv.gz") {
                    "SimpleCount"
                } else {
                    return Err(user(format!("File {raw} contains features of the wrong type.")));
                };
                return Err(user(format!("File {} is of the wrong type. It should contain Features of type SVFeature, but instead contains Features of type(s): [{kind}]",file.getURIString())));
            }
        }
    }
    let dest = HtsPath::new(output).map_err(user)?;
    match codec.getFeatureType() {
        "BafEvidence" => return points::<crate::baf_evidence::BafEvidence>(args,files,dest,codec.bci,level),
        "SplitReadEvidence" => return points::<crate::split_read_evidence::SplitReadEvidence>(args,files,dest,codec.bci,level),
        "SiteDepth" => return points::<crate::site_depth::SiteDepth>(args,files,dest,codec.bci,level),
        "DiscordantPairEvidence" => return points::<crate::discordant_pair_evidence::DiscordantPairEvidence>(args,files,dest,codec.bci,level),
        "DepthEvidence" => {}
        _ => return Err(user(format!("No feature output codec found for {output}"))),
    }
    let mut walker = MultiFeatureWalker::<crate::depth_evidence::DepthEvidence>::setDictionaryAndSamples(args,files)?;
    let samples = sampleNames(args, &mut walker.samples);
    let mut sink = codec.makeSink(dest.toPath().map_err(user)?, walker.dictionary.clone(), &samples, level)?;
    if let crate::feature_output_codec::DepthSink::Text(writer) = &mut sink {
        writer.setIndexDeflater(args.get("use-jdk-deflater") == Some("true"));
    }
    let mut outputSink = DepthEvidenceSortMerger::new(walker.dictionary.clone(), sink);
    walker.traverse(|feature,header| {
        if samples.is_empty() || (samples == header.getSampleNames()
            && samples.len() == feature.getCounts().len()) {
            outputSink.write(feature)
        } else {
            outputSink.write(feature.extractSamples(&samples, Some(header))?)
        }
    })?;
    outputSink.close()
}

fn sampleNames(args: &ParsedArguments<'_>, default: &mut Vec<String>) -> Vec<String> {
    let mut samples = Vec::new();
    for sample in args.values("sample-names") {
        if !samples.contains(sample) { samples.push(sample.clone()); }
    }
    if samples.is_empty() { std::mem::take(default) } else { samples }
}

fn points<F: crate::abstract_evidence_sort_merger::PointEvidence>(
    args: &ParsedArguments<'_>, files: &[String], dest: HtsPath, binary: bool, level: i32,
) -> HtsResult<()> {
    use crate::abstract_evidence_sort_merger::AbstractEvidenceSortMerger;
    let mut walker = MultiFeatureWalker::<F>::setDictionaryAndSamples(args,files)?;
    let names = sampleNames(args, &mut walker.samples);
    let selected: std::collections::HashSet<&str> = names.iter().map(String::as_str).collect();
    let mut sink = AbstractEvidenceSortMerger::<F>::makeSortMerger(
        dest.toPath().map_err(user)?, binary, walker.dictionary.clone(),
        names.clone(), level, args.get("use-jdk-deflater") == Some("true"),
    )?;
    walker.traverse(|f,_| {
        if selected.is_empty() || selected.contains(f.getSample()) { sink.write(f)?; }
        Ok(())
    })?;
    sink.close()
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args.iter().map(|s| s.as_ref().to_str().map(str::to_owned)
        .ok_or("Invalid UTF-8 argument")).collect::<Result<Vec<_>,_>>()?;
    let mut specs = FIELDS.to_vec();
    specs.extend_from_slice(feature_walker::OPTIONS);
    let parsed = CommandLineArgumentParser::new(&specs).parseArguments(&raw)
        .map_err(|e| Failure(1,e.message))?;
    let level = integer(&parsed, "compression-level", 4)?;
    if !(0..=9).contains(&level) {
        return Err(Failure(1, format!(
            "Argument compression-level has a bad value: {level}. allowed range [0, 9]."
        )));
    }
    if checkedTempPath(parsed.get("tmp-dir"))?.is_some_and(|dir| !dir.is_dir()) {
        return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
            "Unable to automatically instantiate codec org.broadinstitute.hellbender.utils.codecs.AnnotatedIntervalCodec"));
    }
    with_compression(Level::Writer,parsed.get("use-jdk-deflater") == Some("true"),
        || onTraversalStart(&parsed,level))
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
