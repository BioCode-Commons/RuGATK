//! Local SEG renderer for copy-ratio segments and indexed GENCODE annotation.
#![allow(non_snake_case)]
#[path = "compositeoutput/CompositeOutputRenderer.rs"]
mod composite;
#[path = "AnnotatedIntervalToSegmentVariantContextConverter.rs"]
mod converter;
#[path = "FuncotatorEngine.rs"]
mod engine;
#[path = "dataSources/gencode/segment/SegmentExonUtils.rs"]
mod exon;
#[path = "dataSources/gencode/GencodeFuncotationFactory.rs"]
mod gencode;
#[path = "genelistoutput/GeneListOutputRenderer.rs"]
mod genes;
#[path = "FuncotatorArgumentDefinitions.rs"]
mod options;
#[path = "dataSources/gencode/segment/SegmentExonOverlaps.rs"]
mod overlaps;
#[path = "TranscriptSelectionMode.rs"]
mod selection;
#[path = "simpletsvoutput/SimpleTsvOutputRenderer.rs"]
mod simple;
#[path = "dataSources/DataSourceUtils.rs"]
mod sources;

#[path = "mafOutput/MafOutputRenderer.rs"]
mod maf;
#[path = "OutputRenderer.rs"]
mod render;
#[path = "vcfOutput/VcfOutputRenderer.rs"]
mod vcf;
#[path = "Funcotator.rs"]
pub(crate) mod variant;
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, run_cli},
    reference_context_native::ReferenceContext,
    region_annotated_interval::AnnotatedInterval,
    region_annotated_interval_collection::AnnotatedIntervalCollection,
    variant_walker::native::user,
};
use options::*;
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, path::Path, process::ExitCode};
fn unsupported(detail: &str) -> Failure {
    Failure(69, format!("FuncotateSegments: {detail}"))
}
const MAPPING_DEFAULT: &[&str] = &[
    "MEAN_LOG2_COPY_RATIO:Segment_Mean",
    "CALL:Segment_Call",
    "sample:Sample",
    "sample_id:Sample",
    "NUM_POINTS_COPY_RATIO:Num_Probes",
];
const MAPPING_FULL_NAME: &str = "alias-to-key-mapping";
const ARGS: &[Spec<'static>] = &[
    Spec::new("segments", "", false, false)
        .required()
        .taggable(),
    Spec::new("output", "O", false, false).required(),
    Spec::new(REFERENCE_VERSION_LONG_NAME, "", false, false).required(),
    Spec::new(DATA_SOURCES_PATH_LONG_NAME, "", false, true)
        .required()
        .suppress_file_expansion(),
    Spec::new(OUTPUT_FORMAT_LONG_NAME, "", false, false).required(),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new(MAPPING_FULL_NAME, "", false, true),
    Spec::new(ANNOTATION_DEFAULTS_LONG_NAME, "", false, true),
    Spec::new(ANNOTATION_OVERRIDES_LONG_NAME, "", false, true),
    Spec::new(TRANSCRIPT_SELECTION_MODE_LONG_NAME, "", false, false),
    Spec::new(PREFER_MANE_TRANSCRIPT_MODE, "", true, false),
    Spec::new(TRANSCRIPT_LIST_LONG_NAME, "", false, true),
    Spec::new(MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, "", false, false),
    Spec::new(SPLICE_SITE_WINDOW_SIZE, "", false, false),
    Spec::new(LOOKAHEAD_CACHE_IN_BP_NAME, "", false, false),
    Spec::new(EXCLUSION_FIELDS_LONG_NAME, "", false, true),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("add-output-vcf-command-line", "", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new("create-output-variant-md5", "OVM", true, false),
    Spec::new("lenient", "", true, false),
    Spec::new("sites-only-vcf-output", "", true, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("verbosity", "", false, false),
];
fn field<'a>(args: &'a ParsedArguments<'_>, name: &str) -> Vec<&'a str> {
    args.values(name).iter().map(String::as_str).collect()
}
fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let arg = |name: &str| args.get(name).unwrap_or_default();
    let choice = |name: &str, ty: &str, choices: &[&str], default: usize| -> HtsResult<usize> {
        let Some(raw) = args.get(name) else {
            return Ok(default);
        };
        choices.iter().position(|&v|v==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",choices.join(", "))))
    };
    let int_arg = |key: &str, default: i32| -> HtsResult<i32> {
        let Some(raw) = args.get(key) else {
            return Ok(default);
        };
        parseInt(&JStr::from(raw)).map_err(|_|Failure(1,format!("Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))
    };
    let fmt = choice(
        OUTPUT_FORMAT_LONG_NAME,
        "OutputFormatType",
        &["VCF", "MAF", "SEG"],
        2,
    )?;
    let mode = choice(
        TRANSCRIPT_SELECTION_MODE_LONG_NAME,
        "TranscriptSelectionMode",
        &["BEST_EFFECT", "CANONICAL", "ALL"],
        1,
    )?;
    let min = int_arg(MIN_NUM_BASES_FOR_SEGMENT_FUNCOTATION, 150)?;
    let splice_window = int_arg(SPLICE_SITE_WINDOW_SIZE, 2)?;
    let lookahead = int_arg(LOOKAHEAD_CACHE_IN_BP_NAME, 100000)?;
    for (name, val) in [
        (LOOKAHEAD_CACHE_IN_BP_NAME, lookahead),
        (SPLICE_SITE_WINDOW_SIZE, splice_window),
    ] {
        if val < 0 {
            return Err(Failure(
                1,
                format!("Argument {name} has a bad value: {val}. minimum allowed value 0"),
            ));
        }
    }
    if crate::command_line_program_native::warnEnabled() {
        crate::tool_status::warnOnToolStatus(
            "FuncotateSegments",
            crate::tool_status::ToolStatus::Beta,
        );
    }
    let mut reference = ReferenceContext::new(arg("reference"))?;
    let path = Path::new(arg("segments"));
    if !path.exists() {
        return Err(user(
            HtsPath::new(arg("segments")).map_err(user)?.getURIString(),
        ));
    }
    let segments = AnnotatedIntervalCollection::fromPath(path, None)?;
    if mode == 2 {
        return Err(exception("java.lang.IllegalArgumentException","Cannot funcotate segments with the ALL transcript selection mode.  Please select another mode."));
    }
    let mut defaults =
        engine::splitAnnotationArgsIntoMap(&field(args, ANNOTATION_DEFAULTS_LONG_NAME))?;
    let mut overrides =
        engine::splitAnnotationArgsIntoMap(&field(args, ANNOTATION_OVERRIDES_LONG_NAME))?;
    let selection = selection::Selection {
        user: engine::processTranscriptList(&field(args, TRANSCRIPT_LIST_LONG_NAME)),
        prefer_mane: arg(PREFER_MANE_TRANSCRIPT_MODE) == "true",
        best_effect: mode == 0,
        splice_window,
    };
    let mut roots = field(args, DATA_SOURCES_PATH_LONG_NAME);
    roots.sort();
    let (gtf, gencode) =
        sources::getAndValidateDataSourcesFromPaths(arg(REFERENCE_VERSION_LONG_NAME), &roots)?;
    if arg(REFERENCE_VERSION_LONG_NAME) != "hg38" {
        return Err(unsupported(
            "only hg38 is supported for local segment annotation",
        ));
    }
    let mappings = field(args, MAPPING_FULL_NAME);
    let aliases = engine::splitAnnotationArgsIntoMap(if mappings.is_empty() {
        MAPPING_DEFAULT
    } else {
        &mappings
    })?;
    engine::getUnaccountedForAnnotations(&mut defaults, &gencode);
    engine::getUnaccountedForAnnotations(&mut overrides, &gencode);
    let annotations = simple::Annotations {
        defaults,
        overrides,
        gencode,
    };
    let exclude = field(args, EXCLUSION_FIELDS_LONG_NAME);
    let factory = gencode::GencodeFuncotationFactory::new(&gtf, segments.getRecords())?;
    let mut renderer =
        render::OutputRenderer::createOutputRenderer(fmt, args, &exclude, annotations, &reference)?;
    let result = segments.getRecords().iter().try_for_each(|record| {
        let mut seg = converter::convert(record, &mut reference)?;
        transformAttributesToStandardNames(&mut seg, &aliases)?;
        let is_segment = record.getEnd() - record.getStart() + 1 > min;
        renderer.write(
            &seg,
            is_segment.then(|| factory.createSegmentFuncotations(record, &selection)),
        )
    });
    let closed = renderer.close();
    result?;
    closed?;
    reference.close()?;
    println!("Tool returned:\ntrue");
    Ok(())
}
fn transformAttributesToStandardNames(
    segment: &mut converter::Segment<'_>,
    aliases: &std::collections::BTreeMap<String, String>,
) -> HtsResult<()> {
    let mut seen = std::collections::BTreeMap::new();
    for (key, value) in &mut segment.fields {
        if let Some(alias) = aliases.get(key) {
            key.clone_from(alias);
        }
        if let Some(first) = seen.insert(key.as_str(), value.as_str()) {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!("Duplicate key {key} (attempted merging values {first} and {value})"),
            ));
        }
    }
    Ok(())
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, ARGS, |p| {
        crate::command_line_program_native::withVerbosity(p.get("verbosity"), || execute(p))
    })
}
