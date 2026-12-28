//! Local human WGS entry point for FilterMutectCalls.
#![allow(non_snake_case)]

use crate::{
    apply_bqsr_unique_arguments::integer,
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{MUTECT_AS_FILTER_NAMES, MUTECT_FILTER_NAMES, POLYMERASE_SLIPPAGE_QUAL_KEY},
    gatk_vcf_header_lines_native::{getFilterLine, getInfoLine},
    interval_filtering_vcf_writer_native::{IntervalFilteringVcfWriter, Mode},
    m2_filters_argument_collection::M2FiltersArgumentCollection,
    queryname_sam::getCommandLineWithPlugins,
    reference_context_native::ReferenceContext,
    sharding_vcf_writer_native::maxVariantsPerShard,
    threshold_calculator_native::Strategy,
    variant_walker_base_native::{
        addCommandLine, enabled, internal, run_cli_with_plugins, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::writer::VariantContextWriter,
    vcf::{VCFHeader, VCFHeaderLine, VCFMetadataLine},
};
use rupicard_barclay::argparser::{
    command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments},
    tagged_argument_parser::ParsedArgument,
};
use rupicard_jdk::java::{
    lang::{double, j_str::JStr, object::{JavaEq, JavaHash}},
    util::hash_set::HashSet,
};
use std::{ffi::OsStr, path::{Path, PathBuf}, process::ExitCode};

use super::{FILTERING_STATS_LONG_NAME, FILTERING_STATUS_VCF_KEY, FILTERING_STATS_EXTENSION};
const MODE: &str = "variant-output-filtering";

// M2FiltersArgumentCollection declaration order, before the two
// mode-dependent getters resolve their defaults.
const SPECIFIC: &[(Spec<'static>, Option<&str>)] = &[
    (Spec::new("output", "O", false, false).required(), None),
    (Spec::new("stats", "", false, false), None),
    (Spec::new(FILTERING_STATS_LONG_NAME, "", false, false), None),
    (Spec::new("threshold-strategy", "", false, false), Some("OPTIMAL_F_SCORE")),
    (Spec::new("f-score-beta", "", false, false), Some("1.0")),
    (Spec::new("false-discovery-rate", "", false, false), Some("0.05")),
    (Spec::new("initial-threshold", "", false, false), Some("0.1")),
    (Spec::new("mitochondria-mode", "", true, false), Some("false")),
    (Spec::new("microbial-mode", "", true, false), Some("false")),
    (Spec::new("max-events-in-region", "", false, false), Some("3")),
    (Spec::new("max-events-in-haplotype", "", false, false), Some("2")),
    (Spec::new("max-alt-allele-count", "", false, false), Some("1")),
    (Spec::new("unique-alt-read-count", "unique", false, false), Some("0")),
    (Spec::new("min-median-mapping-quality", "", false, false), Some("-1")),
    (Spec::new("min-median-base-quality", "", false, false), Some("20")),
    (Spec::new("max-median-fragment-length-difference", "", false, false), Some("10000")),
    (Spec::new("min-median-read-position", "", false, false), Some("1")),
    (Spec::new("max-n-ratio", "", false, false), Some("Infinity")),
    (Spec::new("min-reads-per-strand", "", false, false), Some("0")),
    (Spec::new("min-allele-fraction", "", false, false), Some("0.0")),
    (Spec::new("contamination-table", "", false, true), None),
    (Spec::new("contamination-estimate", "", false, false), Some("0.0")),
    (Spec::new("tumor-segmentation", "", false, true), None),
    (Spec::new("orientation-bias-artifact-priors", "ob-priors", false, true), None),
    (Spec::new("log-snv-prior", "", false, false), Some("-13.815510557964275")),
    (Spec::new("log-indel-prior", "", false, false), Some("-16.11809565095832")),
    (Spec::new("log-artifact-prior", "", false, false), Some("-2.302585092994046")),
    (Spec::new("normal-p-value-threshold", "", false, false), Some("0.001")),
    (Spec::new("min-slippage-length", "", false, false), Some("8")),
    (Spec::new("pcr-slippage-rate", "", false, false), Some("0.1")),
    (Spec::new("distance-on-haplotype", "", false, false), Some("100")),
    (Spec::new("long-indel-length", "", false, false), Some("5")),
    (Spec::new("variant", "V", false, false).required().taggable(), None),
    (Spec::new(MODE, "", false, false), None),
];

struct Arguments {
    MTFAC: M2FiltersArgumentCollection,
    mode: Mode,
    shardSize: i32,
}

fn real(name: &str, value: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(value)).map_err(|_| Failure(1, format!(
        "Argument {name} has a bad value: {value}. Failure constructing 'Double' from the string '{value}'."
    )))
}

fn strategy(raw: &str) -> HtsResult<Strategy> {
    match raw {
        "CONSTANT" => Ok(Strategy::CONSTANT),
        "FALSE_DISCOVERY_RATE" => Ok(Strategy::FALSE_DISCOVERY_RATE),
        "OPTIMAL_F_SCORE" => Ok(Strategy::OPTIMAL_F_SCORE),
        "null" => Err(Failure(69, "Native FilterMutectCalls does not support a null threshold strategy".into())),
        _ => Err(Failure(1, format!(
            "Argument threshold-strategy has a bad value: {raw}. '{raw}' is not a valid value for Strategy. Allowed values are Possible values: {{CONSTANT, FALSE_DISCOVERY_RATE, OPTIMAL_F_SCORE}} "
        ))),
    }
}

fn parse(args: &ParsedArguments<'_>) -> HtsResult<Arguments> {
    let mut settings = M2FiltersArgumentCollection::default();
    let mut mode = Mode::Anywhere;
    for (spec, default) in SPECIFIC {
        let key = spec.name;
        let Some(value) = args.get(key) else { continue };
        if value == "null" && default.is_some() && key != "threshold-strategy" {
            return Err(Failure(1, format!("Illegal argument value: Argument '{key}' is not a nullable argument type.")));
        }
        let paths = || args.values(key).iter().map(PathBuf::from).collect::<Vec<_>>();
        match key {
            "threshold-strategy" => settings.thresholdStrategy = strategy(value)?,
            "f-score-beta" => settings.fScoreBeta = real(key, value)?,
            "false-discovery-rate" => settings.maxFalsePositiveRate = real(key, value)?,
            "initial-threshold" => settings.initialPosteriorThreshold = real(key, value)?,
            "mitochondria-mode" | "microbial-mode" if enabled(args, key, false) => {
                return Err(Failure(69, format!("Native FilterMutectCalls does not support --{key}")));
            }
            "max-events-in-region" => settings.maxEventsInRegion = integer(key, value)?,
            "max-events-in-haplotype" => settings.maxEventsInHaplotype = integer(key, value)?,
            "max-alt-allele-count" => settings.numAltAllelesThreshold = integer(key, value)?,
            "unique-alt-read-count" => settings.uniqueAltReadCount = integer(key, value)?,
            "min-median-mapping-quality" => settings.minMedianMappingQuality = integer(key, value)?,
            "min-median-base-quality" => settings.minMedianBaseQuality = integer(key, value)?,
            "max-median-fragment-length-difference" => settings.maxMedianFragmentLengthDifference = integer(key, value)?,
            "min-median-read-position" => settings.minMedianReadPosition = integer(key, value)?,
            "max-n-ratio" => settings.nRatio = real(key, value)?,
            "min-reads-per-strand" => settings.minReadsOnEachStrand = integer(key, value)?,
            "min-allele-fraction" => settings.minAf = real(key, value)?,
            "contamination-table" => settings.contaminationTables = paths(),
            "contamination-estimate" => settings.contaminationEstimate = real(key, value)?,
            "tumor-segmentation" => settings.tumorSegmentationTables = paths(),
            "orientation-bias-artifact-priors" => settings.readOrientationPriorTarGzs = paths(),
            "log-snv-prior" => settings.logSNVPrior = real(key, value)?,
            "log-indel-prior" => settings.logIndelPrior = real(key, value)?,
            "log-artifact-prior" => settings.initialLogPriorOfVariantVersusArtifact = real(key, value)?,
            "normal-p-value-threshold" => settings.normalPileupPValueThreshold = real(key, value)?,
            "min-slippage-length" => settings.minSlippageLength = integer(key, value)?,
            "pcr-slippage-rate" => settings.slippageRate = real(key, value)?,
            "distance-on-haplotype" => settings.maxDistanceToFilteredCallOnSameHaplotype = integer(key, value)?,
            "long-indel-length" => settings.longIndelLength = integer(key, value)?,
            MODE if value != "null" => mode = Mode::from_argument(value)?,
            _ => {}
        }
    }
    if let Some(value) = args.get("read-validation-stringency") {
        if !matches!(value, "STRICT" | "LENIENT" | "SILENT" | "null") {
            return Err(Failure(1, format!(
                "Argument read-validation-stringency has a bad value: {value}. '{value}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} "
            )));
        }
    }
    Ok(Arguments {
        MTFAC: settings, mode, shardSize: maxVariantsPerShard(args.get("max-variants-per-shard"))?,
    })
}

fn getCommandLine(args: &ParsedArguments<'_>) -> HtsResult<String> {
    let mut command = String::from("FilterMutectCalls");
    let mut defaults = Vec::new();
    let prefix = [
        ("intervals", None, true), ("exclude-intervals", None, true),
        ("interval-set-rule", Some("UNION"), false),
        ("interval-padding", Some("0"), false), ("interval-exclusion-padding", Some("0"), false),
        ("interval-merging-rule", Some("ALL"), false), ("read-validation-stringency", Some("SILENT"), false),
        ("input", None, true), ("read-index", None, true),
        ("reference", None, false), ("sequence-dictionary", None, false),
    ];
    let specific = SPECIFIC.iter().map(|(spec, default)| (spec.name, *default, spec.collection));
    for (key, value, collection) in specific.chain(prefix) {
        if !args.has(key) {
            defaults.push((key, value));
            continue;
        }
        if collection && !matches!(key, "intervals" | "exclude-intervals")
            && crate::queryname_sam::appendOriginalCollection(&mut command, args, key)
        {
            continue;
        }
        for (raw, label) in args.values(key).iter().zip(args.tags(key)) {
            let tag = label.as_deref().map(|text| ParsedArgument::of(key, text))
                .transpose().map_err(|e| Failure(1, e.to_string()))?;
            if raw == "null" && tag.is_none() && !collection {
                command.push(' ');
                continue;
            }
            command.push_str(" --");
            if let Some(tag) = &tag {
                command.push_str(&tag.getDisplayString(key));
            } else {
                command.push_str(key);
            }
            command.push(' ');
            match key {
                "output" | "variant" | "reference" | "sequence-dictionary" | "input" | "read-index" => {
                    command.push_str(raw);
                    if let Some(tag) = &tag {
                        command.push_str(&tag.getDisplayString(""));
                    }
                }
                "f-score-beta" | "false-discovery-rate" | "initial-threshold" | "max-n-ratio"
                | "min-allele-fraction" | "contamination-estimate" | "log-snv-prior"
                | "log-indel-prior" | "log-artifact-prior" | "normal-p-value-threshold"
                | "pcr-slippage-rate" => command.push_str(&double::toString(real(key, raw)?)),
                "max-events-in-region" | "max-events-in-haplotype" | "max-alt-allele-count"
                | "unique-alt-read-count" | "min-median-mapping-quality" | "min-median-base-quality"
                | "max-median-fragment-length-difference" | "min-median-read-position"
                | "min-reads-per-strand" | "min-slippage-length" | "distance-on-haplotype"
                | "long-indel-length" | "interval-padding" | "interval-exclusion-padding" => {
                    command.push_str(&integer(key, raw)?.to_string());
                }
                _ => command.push_str(raw),
            }
        }
    }
    defaults.extend([
        ("seconds-between-progress-updates", Some("10.0")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("create-output-bam-index", Some("true")), ("create-output-bam-md5", Some("false")),
        ("output-cram-version", Some("3.1")), ("create-output-variant-index", Some("true")),
        ("create-output-variant-md5", Some("false")), ("max-variants-per-shard", Some("0")),
        ("lenient", Some("false")), ("add-output-sam-program-record", Some("true")),
        ("add-output-vcf-command-line", Some("true")), ("cloud-prefetch-buffer", Some("40")),
        ("cloud-index-prefetch-buffer", Some("-1")), ("disable-bam-index-caching", Some("false")),
        ("sites-only-vcf-output", Some("false")), ("tmp-dir", None),
    ]);
    Ok(getCommandLineWithPlugins(&command, args, &defaults, true, &[]))
}

// Collectors.toSet() initially uses a default Java HashSet. VCFHeader
// retains different descriptions with the same ID, and their iteration
// order determines which one a later lookup sees.
struct HeaderEntry<'a> {
    index: usize,
    line: &'a VCFMetadataLine,
}
impl JavaHash for HeaderEntry<'_> {
    fn java_hash(&self) -> i32 { self.line.hashCode() }
}
impl JavaEq for HeaderEntry<'_> {
    fn java_equals(&self, other: &Self) -> bool { self.line == other.line }
}

fn getFilteredHeader(input: &VCFHeader, args: &ParsedArguments<'_>) -> HtsResult<VCFHeader> {
    let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
    lines.retain(|line| line.getKey() != FILTERING_STATUS_VCF_KEY);
    lines.push(VCFHeaderLine::new(
        FILTERING_STATUS_VCF_KEY,
        "These calls have been filtered by FilterMutectCalls to label false positives with a list of failed filters and true positives with PASS.",
    ).map_err(internal)?.into());
    lines.push(getInfoLine(POLYMERASE_SLIPPAGE_QUAL_KEY)?.into());
    for &name in MUTECT_FILTER_NAMES {
        lines.push(getFilterLine(name)?.into());
    }
    for &name in MUTECT_AS_FILTER_NAMES {
        lines.push(getInfoLine(name)?.into());
    }
    if enabled(args, "add-output-vcf-command-line", true) {
        addCommandLine(&mut lines, "FilterMutectCalls", &getCommandLine(args)?)?;
    }
    let unsupported = |_| Failure(69, "FilterMutectCalls VCF header requires treeified Java HashSet buckets".into());
    let mut set = HashSet::new();
    for (index, line) in lines.iter().enumerate() {
        // Compound metadata uses JVM identity hashes for its enum fields.
        // Distinct Number/Type declarations for a shared ID can therefore
        // change the declaration selected by VCFHeader. Do not guess.
        if let Some(id) = line.getID() {
            let conflict = match line {
                VCFMetadataLine::Info(x) => input.getInfoHeaderLine(id)
                    .is_some_and(|previous| !previous.equalsExcludingDescription(x)),
                VCFMetadataLine::Format(x) => input.getFormatHeaderLine(id)
                    .is_some_and(|previous| !previous.equalsExcludingDescription(x)),
                _ => false,
            };
            if conflict {
                return Err(Failure(69, format!(
                    "Conflicting FilterMutectCalls {} declarations for ID {id}", line.getKey(),
                )));
            }
        }
        set.add(HeaderEntry { index, line }).map_err(unsupported)?;
    }
    let order: Vec<_> = set.iter().map_err(unsupported)?.map(|entry| entry.index).collect();
    drop(set);
    // Move the metadata in iteration order, without cloning the header again.
    let mut pool: Vec<_> = lines.into_iter().map(Some).collect();
    VCFHeader::fromMetaDataAndSamples(
        order.into_iter().filter_map(|i| pool[i].take()),
        input.getGenotypeSamples().to_vec(),
    ).map_err(internal)
}

fn closeTool(writer: &mut dyn VariantContextWriter) -> HtsResult<()> {
    writer.close().map_err(writerError)
}

fn runTool(
    args: &ParsedArguments<'_>,
    bound: Arguments,
    walker: &mut VariantWalkerBase,
    reference: &mut ReferenceContext,
) -> HtsResult<()> {
    let Arguments { MTFAC, mode, shardSize } = bound;
    if mode != Mode::Anywhere && args.values("intervals").is_empty()
        && args.values("exclude-intervals").is_empty()
    {
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    let header = getFilteredHeader(walker.getHeaderForVariants(), args)?;
    let value = |name: &str| args.get(name).filter(|s| *s != "null");
    let output = value("output").ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    let mut writer = if shardSize > 0 {
        let mut dictionary = if enabled(args, "create-output-variant-index", true) {
            walker.getBestAvailableSequenceDictionary().cloned()
        } else {
            None
        };
        VariantWalkerBase::createVCFWriterWithShardLimit(args, &mut dictionary, output, shardSize)?
    } else {
        walker.createVCFWriterAt(args, output)?
    };
    // Filtering applies only to emitted records. The learning and
    // threshold passes still use the full set of traversal intervals.
    let ranges = (mode != Mode::Anywhere).then(|| walker.getIntervals().to_vec());
    let mut filtered;
    let destination: &mut dyn VariantContextWriter = if let Some(ranges) = &ranges {
        filtered = IntervalFilteringVcfWriter::new(writer.as_mut(), ranges, mode, infoEnabled())?;
        &mut filtered
    } else {
        writer.as_mut()
    };
    let result = destination.writeHeader(&header).map_err(writerError).and_then(|()| {
        // Java writes the VCF header before even opening the stats file.
        let default_stats;
        let stats = match value("stats") {
            Some(path) => path,
            None => {
                default_stats = format!("{}.stats", args.get("variant").ok_or("Missing variant")?);
                &default_stats
            }
        };
        let default_output;
        let filtering_stats = match value(FILTERING_STATS_LONG_NAME) {
            Some(path) => path,
            None => {
                default_output = format!("{output}{FILTERING_STATS_EXTENSION}");
                &default_output
            }
        };
        super::run_native(
            walker, reference, destination, &header, MTFAC,
            Path::new(stats), Path::new(filtering_stats),
        )
    });
    result.and(closeTool(destination))
}

fn execute(args: &ParsedArguments<'_>, settings: Arguments) -> HtsResult<()> {
    let master = args.get("sequence-dictionary").filter(|value| *value != "null")
        .map(crate::update_vcf_sequence_dictionary_native::getMasterSequenceDictionary)
        .transpose()?;
    let (mut walker, reference, reads) = VariantWalkerBase::newWithReadHeaders(
        args, &mut Vec::new(), master.as_ref(),
    )?;
    let Some(mut reference) = reference else {
        return Err(Failure(1, "Argument reference was missing: Argument 'reference' is required".into()));
    };
    let status = runTool(args, settings, &mut walker, &mut reference);
    let status = status.and(walker.close());
    drop(reads);
    status.and(reference.close())
}

pub fn run_cli(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options: Vec<_> = SPECIFIC.iter().map(|(option, _)| *option).collect();
    options.push(Spec::new("reference", "R", false, false).required().taggable());
    options.push(Spec::new("sequence-dictionary", "", false, false).taggable());
    options.push(Spec::new("input", "I", false, true).taggable());
    options.push(Spec::new("read-index", "read-index", false, true).taggable());
    options.push(Spec::new("read-validation-stringency", "VS", false, false));
    options.push(Spec::new("disable-bam-index-caching", "DBIC", true, false));
    options.push(Spec::new("max-variants-per-shard", "", false, false));
    run_cli_with_plugins(args, &options, parse, execute)
}
