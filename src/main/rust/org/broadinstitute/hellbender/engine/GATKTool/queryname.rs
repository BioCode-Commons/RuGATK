//! Shared SAM input and output for the GATK 4.7.0.0 read walkers.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::open_reader,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySAMFileWriter, FactorySamReader, SAMFileHeader, SAMFileWriterFactory,
        SAMProgramRecord, SAMRecordError, SAMWriterError, SamReader, SamReaderError,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, fmt::Display, path::Path, process::ExitCode};
pub(crate) fn sam_error(e: SAMRecordError) -> Failure {
    exception(e.className(), e)
}

#[cold]
#[track_caller]
pub(crate) fn exception(class: &str, message: impl Display) -> Failure {
    Failure(
        3,
        format!(
            "{class}: {message}\nRust source: {}",
            std::panic::Location::caller()
        ),
    )
}

pub(crate) fn reader_error(err: SamReaderError) -> Failure {
    exception(err.className(), err)
}
pub(crate) fn writer_error(err: SAMWriterError) -> Failure {
    exception(err.className(), err)
}

fn isDuplicateSet(tool: &str) -> bool {
    cfg!(feature = "preview-file-tools") && tool == "DownsampleByDuplicateSet"
}

// The shared SAM argument names can also denote plain String or File
// fields. Only opt in the GATKPath fields declared for PrintReads.
pub(crate) fn isPrintReadsTaggedPath(tool: &str, key: &str) -> bool {
    tool == "PrintReads" && matches!(key,
        "input" | "read-index" | "output" | "reference" | "sequence-dictionary" | "tmp-dir"
    )
}

// java.io.File.getAbsolutePath collapses redundant separators on Unix
// but preserves "." and "..". Only render diagnostics with this spelling.
// The original path is still passed to the writer, including through symlinks.
fn transferDiagnosticPath(path: &Path) -> Option<std::path::PathBuf> {
    #[cfg(unix)]
    if let Some(raw) = path.to_str() {
        let mut result = if path.is_absolute() {
            std::path::PathBuf::from("/")
        } else {
            std::env::current_dir().ok()?
        };
        for part in raw.split('/').filter(|part| !part.is_empty()) {
            result.push(part);
        }
        return Some(result);
    }
    std::path::absolute(path).ok()
}

// In the Linux C locale, the launcher decodes non-ASCII argument bytes as
// replacement characters. File.getAbsolutePath() preserves them, but the
// subsequent GATKPath conversion fails before ReadUtils can open the writer.
#[cfg(target_os = "linux")]
fn validateTransferOutput(output: &str) -> HtsResult<()> {
    let locale = ["LC_ALL", "LC_CTYPE", "LANG"]
        .into_iter()
        .filter_map(std::env::var_os)
        .find(|value| !value.is_empty());
    if locale.is_some_and(|value| value != "C" && value != "POSIX") {
        return Ok(());
    }
    let path = Path::new(output);
    let absolute = transferDiagnosticPath(path);
    // The ASCII diagnostic stream prints one '?' per unmappable input byte.
    let display: String = absolute.as_deref().unwrap_or(path)
        .as_os_str().as_encoded_bytes().iter()
        .map(|&b| if b.is_ascii() { char::from(b) } else { '?' })
        .collect();
    Err(exception(
        "java.nio.file.InvalidPathException",
        format_args!("Malformed input or input contains unmappable characters: {display}"),
    ))
}

#[cold]
fn samOpenFailure(tool: &str, path: &Path, err: SAMWriterError) -> Failure {
    use std::{error::Error, io::{Error as IoError, ErrorKind}};

    if (isDuplicateSet(tool) || tool == "TransferReadTags")
        && err.to_string().starts_with("Error opening file: ")
    {
        // SAMFileWriterFactory retains the OS error inside RuntimeIOException.
        // Inspect that cause rather than probing the path again after failure.
        let mut source = err.source();
        while let Some(cause) = source {
            if let Some(io) = cause.downcast_ref::<IoError>() {
                let (class, reason) = match io.kind() {
                    ErrorKind::IsADirectory => ("FileSystemException", ": Is a directory"),
                    ErrorKind::NotADirectory => ("FileSystemException", ": Not a directory"),
                    ErrorKind::NotFound => ("NoSuchFileException", ""),
                    ErrorKind::PermissionDenied => ("AccessDeniedException", ""),
                    _ => { source = cause.source(); continue; }
                };
                // ReadUtils uses an absolute output path for TransferReadTags.
                // Preserve nonexistent components without opening the file a second time.
                let absolute = if tool == "TransferReadTags" { transferDiagnosticPath(path) } else { None };
                let diagnostic_path = absolute.as_deref().unwrap_or(path);
                return exception(err.className(), format_args!(
                    "{err}\nCaused by: java.nio.file.{class}: {}{reason}", diagnostic_path.display(),
                ));
            }
            source = cause.source();
        }
    }
    writer_error(err)
}

pub(crate) fn unsupported(message: &str) -> Failure {
    Failure(
        69,
        format!("Queryname SAM: {message} is unsupported in the JVM-free build"),
    )
}

// Barclay serializes explicitly set fields in declaration order, then the defaults.
// None denotes a field with no default string in the @PG CL attribute.
pub(crate) fn getCommandLine(tool: &str, args: &ParsedArguments<'_>) -> String {
    let declarations = &[
            ("unmapped-sam", None),
            ("output", None),
            ("bqsr-recal-file", None),
            ("preserve-qscores-less-than", (tool == "ApplyBQSR").then_some("6")),
            ("use-original-qualities", (tool == "ApplyBQSR").then_some("false")),
            ("quantize-quals", (tool == "ApplyBQSR").then_some("0")),
            ("static-quantized-quals", None),
            ("round-down-quantized", (tool == "ApplyBQSR").then_some("false")),
            ("emit-original-quals", (tool == "ApplyBQSR").then_some("false")),
            ("global-qscore-prior", (tool == "ApplyBQSR").then_some("-1.0")),
            ("allow-missing-read-group", (tool == "ApplyBQSR").then_some("false")),
            ("refactor-cigar-string", (tool == "SplitNCigarReads").then_some("false")),
            ("skip-mapping-quality-transform", (tool == "SplitNCigarReads").then_some("false")),
            ("max-reads-in-memory", (tool == "SplitNCigarReads").then_some("150000")),
            ("max-mismatches-in-overhang", (tool == "SplitNCigarReads").then_some("1")),
            ("max-bases-in-overhang", (tool == "SplitNCigarReads").then_some("40")),
            ("do-not-fix-overhangs", (tool == "SplitNCigarReads").then_some("false")),
            ("process-secondary-alignments", (tool == "SplitNCigarReads").then_some("false")),
            ("output-statistics", None),
            ("q-trimming-threshold", (tool == "ClipReads").then_some("-1")),
            ("cycles-to-trim", None),
            ("clip-sequences-file", None),
            ("clip-sequence", None),
            ("clip-representation", (tool == "ClipReads").then_some("WRITE_NS")),
            ("read", None),
            ("clip-adapter", (tool == "ClipReads").then_some("false")),
            ("min-read-length-to-output", (tool == "ClipReads").then_some("0")),
            ("read-tags", None),
            ("split-sample", (tool == "SplitReads").then_some("false")),
            (
                "split-read-group",
                (tool == "SplitReads").then_some("false"),
            ),
            (
                "split-library-name",
                (tool == "SplitReads").then_some("false"),
            ),
            (
                "ref-base-quality",
                (tool == "ReadAnonymizer").then_some("60"),
            ),
            (
                "use-simple-cigar",
                (tool == "ReadAnonymizer").then_some("false"),
            ),
            ("max-depth-per-sample", (tool == "MethylationTypeCaller").then_some("0")),
            ("intervals", None),
            ("exclude-intervals", None),
            ("interval-set-rule", Some("UNION")),
            ("interval-padding", Some("0")),
            ("interval-exclusion-padding", Some("0")),
            ("interval-merging-rule", Some("ALL")),
            ("input", None),
            ("read-index", None),
            ("read-validation-stringency", Some("SILENT")),
            ("reference", None),
            ("sequence-dictionary", None),
            ("seconds-between-progress-updates", Some("10.0")),
            ("disable-sequence-dictionary-validation", Some("false")),
            ("create-output-bam-index", Some("true")),
            ("create-output-bam-md5", Some("false")),
            ("output-cram-version", Some("3.1")),
            ("create-output-variant-index", Some("true")),
            ("create-output-variant-md5", Some("false")),
            ("max-variants-per-shard", Some("0")),
            ("lenient", Some("false")),
            ("add-output-sam-program-record", Some("true")),
            ("add-output-vcf-command-line", Some("true")),
            ("cloud-prefetch-buffer", Some("40")),
            ("cloud-index-prefetch-buffer", Some("-1")),
            ("disable-bam-index-caching", Some("false")),
            ("sites-only-vcf-output", Some("false")),
            ("tmp-dir", None),
        ];
    if matches!(tool, "AddFlowBaseQuality" | "AddFlowSNVQuality" | "FlowFeatureMapper") {
        use crate::flow_based_argument_collection_native::FlowBasedArgumentCollection;
        let mut flow = vec![("output", None)];
        let bands;
        if tool == "FlowFeatureMapper" {
            use crate::flow_feature_mapper::FlowFeatureMapper;
            flow.extend(FlowFeatureMapper::ARGUMENTS.iter().map(|(s, d)| (s.name, *d)));
            flow.push(("emit-ref-confidence", Some("NONE")));
            bands = (1..=60).chain([70,80,90,99]).map(|x| x.to_string()).collect::<Vec<_>>();
            if args.values("gvcf-gq-bands").is_empty() {
                flow.extend(bands.iter().map(|s| ("gvcf-gq-bands", Some(s.as_str()))));
            } else { flow.push(("gvcf-gq-bands", None)); }
            flow.extend([("floor-blocks",Some("false")),("include-qc-failed-reads",Some("false"))]);
        }
        if tool == "AddFlowBaseQuality" {
            flow.extend([
                ("minimal-error-rate", Some("0.001")),
                ("maximal-quality-score", Some("93")),
                ("replace-quality-mode", Some("false")),
            ]);
        }
        flow.extend(FlowBasedArgumentCollection::ARGUMENTS.iter().map(|(s, d)| (s.name, *d)));
        if tool == "AddFlowSNVQuality" {
            flow.extend([
                ("max-phred-score", Some("NaN")),
                ("keep-supplementary-alignments", Some("true")),
                ("include-qc-failed-read", Some("true")),
                ("snvq-mode", Some("Geometric")),
                ("output-quality-attribute", None),
                ("debug-read-name", None),
                ("debug-collect-stats-into", None),
            ]);
        }
        flow.extend(declarations.iter().copied().skip_while(|(key, _)| *key != "intervals"));
        getCommandLineWithSpecialArguments(tool, args, &flow, true)
    } else if isDuplicateSet(tool) {
        let mut fields = vec![
            ("output", None),
            ("fraction-to-keep", Some("0.0")),
            ("min-reads", Some("1")),
            ("min-per-strand-reads", Some("0")),
        ];
        for item in declarations.iter().copied().skip_while(|(key, _)| *key != "intervals") {
            // ReadInputArgumentCollection declares the validation stringency
            // before the explicit indexes. Barclay preserves that order.
            if item.0 == "read-index" {
                continue;
            }
            fields.push(item);
            if item.0 == "read-validation-stringency" {
                fields.push(("read-index", None));
            }
        }
        getCommandLineWithSpecialArguments(tool, args, &fields, true)
    } else {
        getCommandLineWith(tool, args, declarations)
    }
}

pub(crate) fn getCommandLineWith(
    tool: &str,
    args: &ParsedArguments<'_>,
    declarations: &[(&str, Option<&str>)],
) -> String {
    getCommandLineWithSpecialArguments(tool, args, declarations, false)
}

pub(crate) fn getCommandLineWithSpecialArguments(
    tool: &str,
    args: &ParsedArguments<'_>,
    declarations: &[(&str, Option<&str>)],
    specialArgumentsFirst: bool,
) -> String {
    getCommandLineWithPlugins(tool, args, declarations, specialArgumentsFirst, &[])
}

/// Barclay uses original collection operands for display when a .list
/// or .args file was expanded. Values used by the tool stay expanded.
/// Recover tags from the expanded element spans without rereading files.
pub(crate) fn appendOriginalCollection(
    command: &mut String, args: &ParsedArguments<'_>, key: &str,
) -> bool {
    use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
    if !args.has(key) { return false; }
    let expansion = |v: &str| v.ends_with(".list") || v.ends_with(".args");
    let supplied = || args.occurrences()
        .filter_map(move |(name, value)| if name == key { value } else { None });
    if !supplied().any(expansion) {
        if args.values(key).is_empty() {
            command.push(' ');
            return true;
        }
        return false;
    }
    let tags = args.tags(key);
    let first = tags.first().and_then(Option::as_deref);
    let mixed = tags.iter().any(|t| t.as_deref() != first);
    let width = if mixed {
        // Multiple expansions with different tags lose the original
        // boundaries. Preserve the expanded tagged values in that case.
        if supplied().filter(|s| expansion(s)).count() != 1
            || supplied().any(|s| s == "null") || tags.len() < supplied().count()
        {
            return false;
        }
        tags.len() + 1 - supplied().count()
    } else {
        1
    };
    let mut offset = 0;
    for value in supplied() {
        let label = if mixed { tags[offset].as_deref() } else { first };
        if let Some(tag) = label.and_then(|t| ParsedArgument::of(key, t).ok()) {
            command.push_str(&format!(
                " --{} {value}{}", tag.getDisplayString(key), tag.getDisplayString(""),
            ));
        } else {
            command.push_str(&format!(" --{key} {value}"));
        }
        offset += if expansion(value) { width } else { 1 };
    }
    true
}

/// Annotation descriptor fields follow the command and read-filter fields.
/// Barclay still serializes all explicit values before any defaults.
pub(crate) fn getCommandLineWithPlugins(
    tool: &str,
    args: &ParsedArguments<'_>,
    declarations: &[(&str, Option<&str>)],
    specialArgumentsFirst: bool,
    plugins: &[(&str, Option<&str>)],
) -> String {
    let name = tool.split_ascii_whitespace().next();
    let realignment = name == Some("FilterAlignmentArtifacts");
    let variant_plugins = matches!(name,
        Some("GenotypeGVCFs" | "GenomicsDBImport" | "CombineGVCFs" | "ReblockGVCF"));
    let duplicateSet = isDuplicateSet(tool);
    let renderFilterSets = duplicateSet || tool == "PrintReads" || variant_plugins;
    let mut command = tool.to_owned();
    let mut defaults = String::new();
    let config = crate::config_factory_native::getGATKConfig();
    let active = |name: &str| {
        (name == "MateDistantReadFilter" && tool == "PrintDistantMates")
            || args
                .values("read-filter")
                .iter()
                .chain(args.values("inverted-read-filter"))
                .any(|s| s == name)
    };
    let mut leading = [
        ("verbosity", Some("INFO")),
        ("QUIET", Some("false")),
        ("help", Some("false")),
        ("version", Some("false")),
        ("showHidden", Some("false")),
    ];
    if specialArgumentsFirst || matches!(
        tool,
        "PrintReads" | "UnmarkDuplicates" | "AddOriginalAlignmentTags"
            | "PrintDistantMates" | "ReadAnonymizer" | "SplitReads"
            | "FixMisencodedBaseQualityReads" | "RevertBaseQualityScores" | "TransferReadTags"
    ) {
        leading.rotate_left(2);
    }
    for (key, default) in declarations.iter().copied().chain(leading).chain([
        ("use-jdk-deflater", Some("false")),
        ("use-jdk-inflater", Some("false")),
        ("gcs-max-retries", Some("20")),
        ("gcs-project-for-requester-pays", Some("")),
        (crate::config_factory_native::GATK_CONFIG_FILE_OPTION, None),
        ("read-filter", None),
        ("inverted-read-filter", None),
        ("disable-read-filter", None),
        ("disable-tool-default-read-filters", Some("false")),
        (
            "ambig-filter-frac",
            active("AmbiguousBaseReadFilter").then_some("0.05"),
        ),
        ("ambig-filter-bases", None),
        ("read-filter-expression", None),
        (
            "mate-too-distant-length",
            active("MateDistantReadFilter").then_some("1000"),
        ),
        ("library", None),
        ("keep-reverse-strand-only", None),
        (
            "minimum-mapping-quality",
            if realignment {
                Some("20")
            } else if tool == "CollectInsertSizeMetricsSpark" {
                Some("0")
            } else {
                active("MappingQualityReadFilter").then_some("10")
            },
        ),
        ("maximum-mapping-quality", None),
        (
            "filter-too-short",
            active("OverclippedReadFilter").then_some("30"),
        ),
        (
            "dont-require-soft-clips-both-ends",
            active("OverclippedReadFilter").then_some("false"),
        ),
        (
            "max-clipped-bases",
            active("ExcessiveEndClippedReadFilter").then_some("1000"),
        ),
        ("keep-intervals", None),
        ("black-listed-lanes", None),
        ("keep-read-group", None),
        ("read-group-black-list", None),
        ("max-soft-clipped-ratio", None),
        ("max-soft-clipped-leading-trailing-ratio", None),
        (
            "max-fragment-length",
            active("FragmentLengthReadFilter").then_some("1000000"),
        ),
        (
            "min-fragment-length",
            active("FragmentLengthReadFilter").then_some("0"),
        ),
        ("read-name", None),
        ("sample", None),
        ("read-filter-tag", None),
        (
            "read-filter-tag-comp",
            active("ReadTagValueFilter").then_some("0.0"),
        ),
        (
            "read-filter-tag-op",
            active("ReadTagValueFilter").then_some("EQUAL"),
        ),
        ("max-read-length", realignment.then_some("2147483647")),
        (
            "min-read-length",
            if realignment { Some("30") } else { active("ReadLengthReadFilter").then_some("1") },
        ),
        ("platform-filter-name", None),
        (
            "read-filter-max-hmer",
            active("FlowBasedTPAttributeValidReadFilter").then_some("12"),
        ),
    ]).chain(plugins.iter().copied()) {
        // SpecialArgumentsCollection declares arguments_file between
        // version and showHidden. Keep every supplied path in @PG even
        // though the parser opens repeated files only once.
        if key == "showHidden" && renderFilterSets && args.has("arguments_file")
            && !appendOriginalCollection(&mut command, args, "arguments_file") {
            for file in args.values("arguments_file") {
                command.push_str(" --arguments_file ");
                command.push_str(&rupicard_jdk::java::io::file::file_name(file));
            }
        }
        // Spark conf is a repeatable Barclay argument. A cleared list
        // still occupies one field in the serialized command header.
        let display_collection = key == "conf"
            || (tool == "PrintReads" && matches!(key, "input" | "read-index"))
            || ((tool == "PrintReads" || variant_plugins) && matches!(key,
            "read-filter" | "inverted-read-filter"
            | "disable-read-filter" | "read-filter-expression" | "read-name"
            | "sample" | "library" | "platform-filter-name" | "black-listed-lanes"
        )) || (variant_plugins && matches!(key,
            "keep-intervals" | "read-group-black-list" | "annotation" | "annotation-group"
            | "annotations-to-exclude" | "keep-specific-combined-raw-annotation"
            | "founder-id" | "flow-order-for-annotations"
        ));
        if display_collection && args.has(key) {
            // Expanding any member makes Barclay display the whole original
            // collection. This includes tagged aliases and discarded groups.
            // Only the display uses these values. Readers use the final paths.
            if args.originalCommandLineValues(key)
                .any(|v| v.ends_with(".list") || v.ends_with(".args"))
            {
                for original in args.originalCommandLineValues(key) {
                    command.push_str(" --");
                    command.push_str(key);
                    command.push(' ');
                    command.push_str(original);
                }
                continue;
            }
            if args.values(key).is_empty() {
                command.push(' ');
                continue;
            }
        }
        if duplicateSet && matches!(key,
            "input" | "read-index"
            | "read-filter" | "inverted-read-filter" | "read-filter-expression"
            | "disable-read-filter" | "read-name" | "sample" | "library" | "platform-filter-name"
            | "black-listed-lanes"
        ) && appendOriginalCollection(&mut command, args, key) {
            continue;
        }
        let values = args.values(key);
        if duplicateSet && ((values.is_empty() && default.is_none() && args.has(key))
            || (values == ["null"] && !args.tags(key).first().is_some_and(Option::is_some)))
        {
            // Explicitly cleared collections and nullable scalars render
            // an empty field in Barclay's space-joined argument list.
            command.push(' ');
            continue;
        }
        if values.is_empty() {
            // GenomicsDBImport overrides both buffers before initializing GATKTool.
            let configured = if name == Some("GenomicsDBImport")
                && matches!(key, "cloud-prefetch-buffer" | "cloud-index-prefetch-buffer")
            {
                None
            } else {
                config.as_ref().and_then(|cfg| crate::config_factory_native::argumentDefault(cfg, key))
            };
            if let Some(value) = configured.or(default) {
                defaults.push_str(&format!(" --{key} {value}"));
            }
        } else if (key == crate::config_factory_native::GATK_CONFIG_FILE_OPTION && values == ["null"])
            || (realignment && values == ["null"] && matches!(
                key, "read-validation-stringency" | "output-cram-version" | "gcs-project-for-requester-pays"
            ))
            || ((tool == "PrintReads" || variant_plugins) && values == ["null"] && matches!(
                key, "output-cram-version" | "gcs-project-for-requester-pays"
                    | "interval-set-rule" | "interval-merging-rule"
                    | "maximum-mapping-quality" | "keep-read-group" | "read-filter-tag"
            ))
            || (variant_plugins && values == ["null"] && matches!(
                key, "read-filter-tag-comp" | "read-filter-tag-op" | "ambig-filter-bases"
                    | "max-soft-clipped-ratio" | "max-soft-clipped-leading-trailing-ratio"
            ))
            || ((matches!(key, "tmp-dir" | "reference")
                || ((realignment || tool == "PrintReads") && key == "sequence-dictionary"))
                && scalarGATKPath(args, key).is_none())
        {
            // A cleared optional field renders as an empty argument string
            // in Barclay. Its separating space remains in the joined CL.
            command.push(' ');
        } else if renderFilterSets && values.len() > 1 && key == "sample" {
            // SampleReadFilter uses HashSet<String>. Iteration order is
            // that of the underlying JDK HashMap, even for colliding keys.
            use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
            let mut samples = StringValueMap::default();
            for value in values {
                samples.put(Some(JStr::from(value.as_str())), value.as_str());
            }
            for value in samples.values() {
                command.push_str(" --sample ");
                command.push_str(value);
            }
        } else if renderFilterSets && values.len() > 1
            && matches!(key, "library" | "read-name" | "black-listed-lanes" | "platform-filter-name")
        {
            // LinkedHashSet retains the first occurrence. Expansion files
            // were already handled as original operands above.
            let mut seen = std::collections::HashSet::with_capacity(values.len());
            for value in values {
                if seen.insert(value.as_str()) {
                    command.push_str(" --");
                    command.push_str(key);
                    command.push(' ');
                    command.push_str(value);
                }
            }
        } else if key == "metric-accumulation-level" {
            for level in crate::metric_accumulation_level::MetricAccumulationLevel::VALUES {
                let value = level.name();
                if values.iter().any(|v| v == value) {
                    command.push_str(&format!(" --{key} {value}"));
                }
            }
        } else {
            for (i, value) in values.iter().enumerate() {
                // CommandLineProgram.tmpDir is a GATKPath on every tool.
                // Barclay renders the option tag and GATKPath.toString
                // includes it again in the value.
                if key == "tmp-dir" || isPrintReadsTaggedPath(tool, key)
                    || (name == Some("CombineGVCFs") && key == "reference")
                    || (duplicateSet && matches!(key,
                    "input" | "read-index" | "reference" | "sequence-dictionary" | "output"
                )) {
                    use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
                    if let Some(tag) = args.tags(key).get(i).and_then(Option::as_deref)
                        .and_then(|s| ParsedArgument::of(key, s).ok())
                    {
                        command.push_str(&format!(
                            " --{} {value}{}", tag.getDisplayString(key), tag.getDisplayString(""),
                        ));
                        continue;
                    }
                }
                if ((realignment || tool == "PrintReads" || variant_plugins) && matches!(
                    key, "gcs-max-retries" | "cloud-prefetch-buffer" | "cloud-index-prefetch-buffer"
                )) || (duplicateSet && matches!(key, "min-reads" | "min-per-strand-reads")) || matches!(
                    key,
                    "q-trimming-threshold"
                        | "min-read-length-to-output"
                        | "mate-too-distant-length"
                        | "max-depth-per-sample"
                        | "interval-padding"
                        | "interval-exclusion-padding"
                        | "max-period"
                        | "max-repeats"
                        | "reference-sequence-buffer-size"
                        | "minimum-depth"
                        | "sampling-min-mq"
                        | "pileup-padding"
                        | "min-loci-count"
                        | "api-mono-threshold"
                        | "threads"
                        | "down-sample-size"
                        | "shard-size"
                        | "ref-base-quality"
                        | "maximal-quality-score"
                        | "snv-identical-bases"
                        | "snv-identical-bases-after"
                        | "surrounding-median-quality-size"
                        | "surrounding-mean-quality-size"
                        | "gvcf-gq-bands"
                        | "flow-quantization-bins"
                        | "flow-probability-scaling-factor"
                        | "flow-order-cycle-length"
                        | "preserve-qscores-less-than"
                        | "quantize-quals"
                        | "static-quantized-quals"
                        | "width"
                        | "minimum-mapping-quality"
                        | "maximum-mapping-quality"
                        | "ambig-filter-bases"
                        | "filter-too-short"
                        | "max-clipped-bases"
                        | "min-fragment-length"
                        | "max-fragment-length"
                        | "max-variants-per-shard"
                        | "max-read-length"
                        | "min-read-length"
                        | "read-filter-max-hmer"
                        | "denovo-parent-gq-threshold"
                        | "denovo-depth-threshold"
                ) {
                    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
                    if let Ok(number) = parseInt(&JStr::from(value.as_str())) {
                        command.push_str(&format!(" --{key} {number}"));
                        continue;
                    }
                }
                if ((realignment || tool == "PrintReads") && key == "seconds-between-progress-updates")
                    || (tool == "PathSeqScoreSpark" && matches!(key, "min-score-identity" | "identity-margin"))
                    || (duplicateSet && matches!(key, "fraction-to-keep" | "seconds-between-progress-updates")) || matches!(
                    key,
                    "histogram-plot-deviations-tolerance"
                        | "dirichlet-prior-pseudo-count"
                        | "pseudo-count-weight-decay-rate"
                        | "het-to-hom-ratio"
                        | "global-qscore-prior"
                        | "minimal-error-rate"
                        | "max-phred-score"
                        | "limit-score"
                        | "min-score"
                        | "max-score"
                        | "flow-fill-empty-bins-value"
                        | "ambig-filter-frac"
                        | "max-soft-clipped-ratio"
                        | "max-soft-clipped-leading-trailing-ratio"
                ) {
                    use rupicard_jdk::java::lang::{double, j_str::JStr};
                    if let Ok(number) = double::parseDouble(&JStr::from(value.as_str())) {
                        command.push_str(&format!(" --{key} {}", double::toString(number)));
                        continue;
                    }
                }
                if matches!(
                    key,
                    "read-filter-tag-comp" | "min-category-reads-percentage"
                ) {
                    if let Ok(number) =
                        ruhtsjdk::htsjdk::samtools::util::FormatUtil::new().parseFloat(value)
                    {
                        command.push_str(&format!(
                            " --{key} {}",
                            rupicard_jdk::java::lang::double::floatToString(number)
                        ));
                        continue;
                    }
                }
                command.push_str(&format!(" --{key} {value}"));
            }
        }
    }
    command.push_str(&defaults);
    command
}

pub(crate) fn getHeaderForSAMWriter(
    tool: &str,
    header: &mut SAMFileHeader,
    args: &ParsedArguments<'_>,
) -> HtsResult<()> {
    getHeaderForSAMWriterWithCommand(tool, header, args, || Ok(getCommandLine(tool, args)))
}

pub(crate) fn getHeaderForSAMWriterWithCommand(
    tool: &str,
    header: &mut SAMFileHeader,
    args: &ParsedArguments<'_>,
    command: impl FnOnce() -> HtsResult<String>,
) -> HtsResult<()> {
    if args.get("add-output-sam-program-record") != Some("false") {
        let name = format!("GATK {tool}");
        let mut id = name.clone();
        let mut count = 1;
        while header.getProgramRecord(id.as_str()).is_some() {
            id = format!("{name}.{count}");
            count += 1;
        }
        let mut pg = SAMProgramRecord::new(id);
        pg.setProgramVersion(Some("4.7.0.0"));
        pg.setCommandLine(Some(&command()?));
        pg.setProgramName(Some(&name));
        header
            .addProgramRecord(pg)
            .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
    }
    Ok(())
}

// Match SAMFileWriterFactory.makeWriter, including a file named ".cram".
fn writesCRAM(path: &Path) -> bool {
    ruhtsjdk::htsjdk::samtools::SamReaderType::CRAM_TYPE
        .hasValidFileExtension(path.file_name().and_then(|s| s.to_str()))
}

/// A tagged operand called "null" is a literal path in Barclay.
pub(crate) fn scalarGATKPath<'a>(args: &'a ParsedArguments<'_>, key: &str) -> Option<&'a str> {
    args.get(key).filter(|&v| v != "null" || args.tags(key).first().is_some_and(Option::is_some))
}

pub(crate) fn createSAMWriter(
    tool: &str,
    presorted: bool,
    header: SAMFileHeader,
    args: &ParsedArguments<'_>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    let reference = scalarGATKPath(args, "reference").map(Path::new);
    let temp = scalarGATKPath(args, "tmp-dir").map(Path::new);
    createSAMWriterWithPaths(tool, presorted, header, args, None, reference, temp)
}

pub(crate) fn createSAMWriterWithPaths(
    tool: &str,
    presorted: bool,
    header: SAMFileHeader,
    args: &ParsedArguments<'_>,
    bound: Option<&crate::gatk_path::GATKPath<'_>>,
    reference: Option<&Path>,
    temp: Option<&Path>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    let output = args.get("output").expect("required output");
    #[cfg(target_os = "linux")]
    if tool == "TransferReadTags" && !output.is_ascii() {
        validateTransferOutput(output)?;
    }
    // GATKTool.createSAMWriter skips the isCram() check when a reference
    // was supplied. Both paths dereference the output before opening a file.
    if output == "null" && scalarGATKPath(args, "output").is_none() {
        let method = if reference.is_none() {
            "isCram"
        } else {
            "toPath"
        };
        return Err(exception(
            "java.lang.NullPointerException",
            format_args!(r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.{method}()" because "outputPathSpecifier" is null"#),
        ));
    }
    // Decode a GATKPath destination for I/O and retain its spelling in @PG.
    let path = match bound {
        Some(spec) => {
            if reference.is_none() && spec.asHtsPath().isCram() {
                return Err(Failure(2, "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into()));
            }
            spec.toPath()?
        }
        None => Path::new(output),
    };
    createSAMWriterAtPath(tool, presorted, args, path, temp, reference, || {
        let mut header = header;
        getHeaderForSAMWriter(tool, &mut header, args)?;
        Ok(header)
    })
}

// Keep the original directory in the command line recorded by SplitReads.
pub(crate) fn createSAMWriterAt(
    tool: &str,
    presorted: bool,
    args: &ParsedArguments<'_>,
    path: &Path,
    prepare_header: impl FnOnce() -> HtsResult<SAMFileHeader>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    createSAMWriterAtWithTemp(tool, presorted, args, path, scalarGATKPath(args, "tmp-dir").map(Path::new), prepare_header)
}

pub(crate) fn createSAMWriterAtWithTemp(
    tool: &str,
    presorted: bool,
    args: &ParsedArguments<'_>,
    path: &Path,
    temp: Option<&Path>,
    prepare_header: impl FnOnce() -> HtsResult<SAMFileHeader>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    let reference = scalarGATKPath(args, "reference").map(Path::new);
    createSAMWriterAtPath(tool, presorted, args, path, temp, reference, prepare_header)
}

fn createSAMWriterAtPath(
    tool: &str,
    presorted: bool,
    args: &ParsedArguments<'_>,
    path: &Path,
    temp: Option<&Path>,
    reference: Option<&Path>,
    prepare_header: impl FnOnce() -> HtsResult<SAMFileHeader>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    use ruhtsjdk::htsjdk::samtools::cram::{common::CramVersions, structure::block::Block};
    let cram = writesCRAM(path)
        || path
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("cram"));
    if cram && reference.is_none() {
        return Err(Failure(2, "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into()));
    }
    let header = prepare_header()?;
    // GATKTool calls ReadUtils.getCRAMVersion even for SAM and BAM.
    // An explicitly cleared String reaches Utils.nonNull before trim().
    if (tool == "PrintReads" || isDuplicateSet(tool)) && args.get("output-cram-version") == Some("null") {
        return Err(exception("java.lang.IllegalArgumentException", "Null object is not allowed here."));
    }
    let config = crate::config_factory_native::getGATKConfig();
    let version = args.get("output-cram-version")
        .or_else(|| config.as_ref().map(|c| c.outputCramVersion()))
        .unwrap_or("3.1");
    let version = match version.trim_matches(|c| c <= ' ') {
        "3.0" => CramVersions::CRAM_v3,
        "3.1" => CramVersions::CRAM_v3_1,
        _ => return Err(Failure(2, format!("Bad input: Unsupported CRAM version '{version}'. Supported values are '3.0' and '3.1'."))),
    };
    if cram {
        if !matches!(
            tool,
            "PrintReads" | "UnmarkDuplicates" | "AddOriginalAlignmentTags"
        ) {
            return Err(unsupported("CRAM output"));
        }
        // The generic BZIP2 compressor has a different Huffman tie order.
        // Fail before opening any output, index or checksum.
        if !cfg!(feature = "apache-bzip2") {
            return Err(unsupported(
                "CRAM output (requires the apache-bzip2 feature)",
            ));
        }
    }
    let mut factory = SAMFileWriterFactory::new();
    // GATKConfig.samjdk_compression_level() and the packaged launcher
    // choose 2 before HTSJDK initializes its static defaults.
    let compression = config.as_ref().map_or(crate::gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
        |c| c.samjdk_compression_level());
    factory.setCompressionLevel(compression);
    // ReadUtils skips index creation for queryname-sorted outputs.
    let read_walker = isDuplicateSet(tool) || matches!(
        tool,
        "PrintDistantMates"
            | "PrintReads"
            | "UnmarkDuplicates"
            | "AddOriginalAlignmentTags"
            | "ReadAnonymizer"
            | "AddFlowBaseQuality"
            | "AddFlowSNVQuality"
            | "SplitNCigarReads"
            | "FixMisencodedBaseQualityReads"
            | "ClipReads"
            | "RevertBaseQualityScores"
            | "ApplyBQSR"
            | "SplitReads"
            | "LeftAlignIndels"
    );
    if read_walker {
        // Avoid handing each owned record to a second allocator for a
        // direct, coordinate-preserving BAM traversal. Keep asynchronous
        // writes on pre-existing paths, streams and tool-specific sorters.
        let direct_bam = presorted
            && matches!(
                tool,
                "PrintReads"
                    | "UnmarkDuplicates"
                    | "AddOriginalAlignmentTags"
                    | "FixMisencodedBaseQualityReads"
                    | "ClipReads"
                    | "RevertBaseQualityScores"
                    | "ApplyBQSR"
                    | "SplitReads"
                    | "LeftAlignIndels"
            )
            && header.getSortOrder() == ruhtsjdk::htsjdk::samtools::SortOrder::coordinate
            && path
                .extension()
                .is_some_and(|e| e.eq_ignore_ascii_case("bam"))
            && path
                .symlink_metadata()
                .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        // ReadAnonymizer buffers records for sorting in its writer.
        // A second queue would transfer each record twice.
        let asynchronous = config.as_ref().is_none_or(|c| c.samjdk_use_async_io_write_samtools());
        factory.setUseAsyncIo(asynchronous && !direct_bam && tool != "ReadAnonymizer" && tool != "SplitNCigarReads" && (tool != "ClipReads" || presorted));
        // The ordered writer commits compressed blocks and index offsets
        // together. Only use its direct path for a new coordinate BAM.
        let ordered_direct = direct_bam
            && matches!(tool, "ClipReads" | "UnmarkDuplicates" | "AddOriginalAlignmentTags");
        let sorted_clip = tool == "ClipReads"
            && !presorted
            && path.extension().is_some_and(|e| e.eq_ignore_ascii_case("bam"))
            && path.symlink_metadata().is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        if ordered_direct || sorted_clip {
            let width = std::thread::available_parallelism().map_or(1, usize::from);
            factory.setOrderedBamWorkers(width.saturating_sub(1).min(6));
        }
    }
    let coordinate = header.getSortOrder() == ruhtsjdk::htsjdk::samtools::SortOrder::coordinate;
    // TransferReadTags passes an absolute File to ReadUtils. It only accepts
    // queryname input, and must still report a requested but skipped index.
    let transfer = !coordinate && tool == "TransferReadTags";
    let requested = (transfer || (read_walker && (coordinate || isDuplicateSet(tool))))
        && args.get("create-output-bam-index").map_or_else(
            || config.as_ref().is_none_or(|c| c.createOutputBamIndex()), |v| v != "false");
    // ReadUtils.createCommonSAMWriter reports a skipped index before opening
    // the output, including for SAM targets and failed open attempts.
    if requested && !coordinate && args.get("verbosity") != Some("ERROR") {
        let absolute = if transfer { transferDiagnosticPath(path) } else { None };
        crate::gatk_annotation_plugin_native::warning("ReadUtils", format_args!(
            "Skipping index file creation for: {}. Index file creation requires reads in coordinate sorted order.",
            absolute.as_deref().unwrap_or(path).display()
        ));
    }
    factory
        .setCreateIndex(requested && coordinate)
        .setCreateMd5File(args.get("create-output-bam-md5") == Some("true"));
    if let Some(tmp) = temp {
        factory.setTempDirectory(Some(tmp));
    }
    if cram {
        factory
            .getCRAMEncodingStrategyMut()
            .setCramVersion(version)
            .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
        // The launcher's default level applies to file headers independently
        // of the compression strategy chosen for data slices.
        return Block::with_file_header_compression_level(
            compression,
            || factory.makeWriter(header, presorted, path, reference),
        )
        .map_err(|e| exception("htsjdk.samtools.util.RuntimeIOException", e))?
        .map_err(writer_error);
    }
    // HTSJDK's static default bypasses the setter's 0..=9 clamp. A BAM
    // opens the output before the compressor rejects an invalid level.
    if !(0..=9).contains(&compression)
        && !ruhtsjdk::htsjdk::samtools::SamReaderType::SAM_TYPE
            .hasValidFileExtension(path.file_name().and_then(|s| s.to_str()))
    {
        if compression == -1 && args.get("use-jdk-deflater") == Some("true") {
            std::fs::File::create(path).map_err(|e| exception("htsjdk.samtools.util.RuntimeIOException", e))?;
            return Err(exception("java.lang.IllegalArgumentException",
                "Compression level must be between 0 and 12, got -1"));
        }
        return factory.makeBAMWriterWithCompressionLevel(header, presorted, path, compression)
            .map_err(|e| if e.to_string().contains("invalid compression level") {
                Failure(3, "java.lang.IllegalArgumentException".into())
            } else { samOpenFailure(tool, path, e) });
    }
    factory
        .makeWriter(header, presorted, path, reference)
        .map_err(|e| samOpenFailure(tool, path, e))
}

// For disposable local BAM readers, overlap independent BGZF members only.
// A single core, small or non-regular inputs, existing output paths and
// alternate output formats retain the regular reader. The reader itself
// requires SILENT, a full scan or long interval, and a synchronous local file.
pub(crate) fn prepareSAMInput(
    reader: &mut FactorySamReader<'_>,
    args: &ParsedArguments<'_>,
    input: &str,
    streams: usize,
) {
    let Some(output) = args.get("output").map(Path::new) else {
        return;
    };
    prepareSAMInputAt(reader, Path::new(input), output, streams);
}

pub(crate) fn prepareSAMInputAt(
    reader: &mut FactorySamReader<'_>,
    input: &Path,
    output: &Path,
    streams: usize,
) {
    if !output
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("sam") || e.eq_ignore_ascii_case("bam"))
        || !matches!(output.try_exists(), Ok(false))
        || !input.metadata()
            .is_ok_and(|m| m.is_file() && m.len() >= 1 << 20)
    {
        return;
    }
    let cpus = std::thread::available_parallelism().map_or(1, usize::from);
    let workers = (cpus - 1) / streams;
    if workers > 0 {
        reader.prepare_bam_inflate_ahead(workers.min(2));
    }
}

pub(crate) fn openAligned(
    args: &ParsedArguments<'_>,
) -> HtsResult<(FactorySamReader<'static>, SAMFileHeader)> {
    let input = match args.values("input") {
        [] => {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Attempted to retrieve null reads!",
            ))
        }
        [input] => input,
        _ => return Err(unsupported("multiple aligned input files")),
    };
    let stringency = args.get("read-validation-stringency").unwrap_or("SILENT");
    if !matches!(stringency, "STRICT" | "LENIENT" | "SILENT") {
        return Err(Failure(1, format!("Argument read-validation-stringency has a bad value: {stringency}. '{stringency}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} ")));
    }
    if args.values("read-index").len() > 1 {
        return Err(unsupported("multiple aligned input indices"));
    }
    let input_error = |e: String| Failure(2, e);
    let ref_source = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(|e| input_error(e.to_string()))?;
    let ref_path = ref_source
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(|e| input_error(e.to_string()))?;
    let reference = ref_path
        .map(crate::gatk_tool_native::initialize_reference)
        .transpose()?;
    let aligned = open_reader(
        input,
        args.get("read-index"),
        ref_path,
        stringency,
        args.get("disable-bam-index-caching") != Some("true"),
    )?;
    let header = aligned
        .getFileHeader()
        .ok_or("Missing read header")?
        .tryClone()
        .map_err(|e| exception(e.className(), e))?;
    if let Some(reference) = &reference {
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let reads = header
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .map(|s| {
                    (
                        s.getSequenceName().unwrap_or_default().to_owned(),
                        s.getSequenceLength(),
                    )
                })
                .collect::<Vec<_>>();
            let is_cram = HtsPath::new(input)
                .map_err(|e| input_error(e.to_string()))?
                .isCram();
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference",
                reference,
                "reads",
                &reads,
                is_cram,
            )?;
        }
    }
    Ok((aligned, header))
}

pub(crate) fn run_cli(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    run_cli_with_level(args, options, crate::gkl_bgzf::Level::Writer, execute)
}

pub(crate) fn run_cli_with_level(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    level: crate::gkl_bgzf::Level,
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    run_cli_with_temp(args, options, level, |args, _| execute(args))
}

pub(crate) fn run_cli_with_temp(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    level: crate::gkl_bgzf::Level,
    execute: impl FnOnce(&ParsedArguments<'_>, Option<&Path>) -> HtsResult<()>,
) -> ExitCode {
    run_cli_with_setup(args, options, level, |_| Ok(()), |parsed, temp, ()| execute(parsed, temp))
}

/// Resolve argument plugins before command-line startup and temporary path validation.
pub(crate) fn run_cli_with_setup<T>(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    level: crate::gkl_bgzf::Level,
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, Option<&Path>, T) -> HtsResult<()>,
) -> ExitCode {
    run_cli_with_usage(args, options, level, None, setup, execute)
}

pub(crate) fn run_cli_with_usage<T>(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    level: crate::gkl_bgzf::Level,
    usage: Option<crate::main_program::ToolUsage>,
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, Option<&Path>, T) -> HtsResult<()>,
) -> ExitCode {
    crate::variant_walker::native::report(run_with_usage(args, options, level, usage, setup, execute))
}

pub(crate) fn run_with_usage<T>(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    level: crate::gkl_bgzf::Level,
    usage: Option<crate::main_program::ToolUsage>,
    setup: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<T>,
    execute: impl FnOnce(&ParsedArguments<'_>, Option<&Path>, T) -> HtsResult<()>,
) -> HtsResult<()> {
    withParsedArguments(args, options, usage, |parsed| {
        let state = setup(parsed)?;
        withCommandLineStartup(parsed, level, usage, |temp| execute(parsed, temp, state))
    })
}

/// Keep parsed options alive for walkers whose predicates borrow arguments.
pub(crate) fn withParsedArguments(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    usage: Option<crate::main_program::ToolUsage>,
    invoke: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> HtsResult<()> {
    let run = || -> HtsResult<()> {
        let tokens = args
            .iter()
            .map(|s| {
                s.as_ref()
                    .to_str()
                    .map(str::to_owned)
                    .ok_or("Invalid UTF-8 argument")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let _config = options.iter().any(|opt| opt.name == crate::config_factory_native::GATK_CONFIG_FILE_OPTION)
            .then(|| {
                use crate::main_program::ToolUsage;
                // These tools discover read filters, including optional ones
                // on reference and variant walkers, without constructing annotations.
                if matches!(usage, Some(ToolUsage::PrintReads | ToolUsage::LocalAssembler | ToolUsage::FastaReferenceMaker
                    | ToolUsage::CountBasesInReference
                    | ToolUsage::VariantsToTable | ToolUsage::FilterMutectCalls | ToolUsage::FindBadGenomicKmersSpark))
                {
                    crate::config_factory_native::initializeReadConfigurations(&tokens)
                } else {
                    crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(&tokens)
                }
            })
            .transpose()?;
        let available = crate::config_factory_native::restrictedReadFilters().map(|names| {
            let mut specs = options.to_vec();
            specs.retain(|arg| crate::read_walker_native::filter_options::native::isAvailable(&names, arg.name));
            specs
        });
        let specs = available.as_deref().unwrap_or(options);
        let parser = CommandLineArgumentParser::new(specs);
        #[cfg(feature = "gkl-bgzf")]
        let variant_filters = matches!(usage, Some(crate::main_program::ToolUsage::CombineGVCFs
            | crate::main_program::ToolUsage::ReblockGVCF));
        #[cfg(not(feature = "gkl-bgzf"))]
        let variant_filters = false;
        let parsed = if variant_filters {
            parser.parseArgumentsWithPlugins(&tokens, |args| {
                if crate::read_walker_native::library::has_header_arguments(args) {
                    crate::read_walker_native::library::resolve_header_plugins(args).map_err(|e| e.1)?;
                }
                Ok(())
            })
        } else {
            parser.parseArguments(&tokens)
        }
            .map_err(|e| {
                if variant_filters && e.class_name == "joptsimple.MultipleArgumentsForOptionException" {
                    return Failure(3, format!("{}: {}", e.class_name, e.message));
                }
                if let Some(usage) = usage {
                    if matches!(usage, crate::main_program::ToolUsage::Embedded(..)) {
                        usage.print_header_argument_error_usage(e.class_name);
                    } else {
                        usage.print_parse_error_usage();
                    }
                }
                let message = e.to_string();
                if usage.is_some_and(|tool| !matches!(tool, crate::main_program::ToolUsage::GermlineCNV(_))) {
                    // jopt-simple displays the short and long option together
                    // for a missing operand, regardless of the alias supplied.
                    if let Some(alias) = message.strip_prefix("Option ")
                        .and_then(|text| text.strip_suffix(" requires an argument"))
                    {
                        if let Some(spec) = specs.iter().find(|s| !s.short.is_empty()
                            && (s.short == alias || s.name == alias))
                        {
                            return Failure(1, format!("Option {}/{} requires an argument", spec.short, spec.name));
                        }
                    }
                }
                Failure(1, message)
            })?;
        if let Some(usage) = usage {
            if usage.handle_special_arguments(&parsed)? {
                return Ok(());
            }
        }
        if variant_filters {
            crate::read_walker_native::library::check_header_arguments(&parsed)
                .inspect_err(|_| {
                    if let Some(tool) = usage {
                        tool.print_parse_error_usage();
                    }
                })?;
        }
        invoke(&parsed)
    };
    run()
}

/// Enter the temporary-directory and compression scopes only after
/// argument and plugin resolution, including required plugin arguments.
pub(crate) fn withCommandLineStartup(
    parsed: &ParsedArguments<'_>,
    level: crate::gkl_bgzf::Level,
    usage: Option<crate::main_program::ToolUsage>,
    execute: impl FnOnce(Option<&Path>) -> HtsResult<()>,
) -> HtsResult<()> {
    crate::command_line_program_native::checkCommandLineHeader(parsed)?;
    let read_tool_temp = |tool| crate::command_line_program_native::checkedReadToolTempPath(
        scalarGATKPath(parsed, "tmp-dir"), tool, parsed.get("verbosity"),
    );
    let temp = match usage {
        #[cfg(feature = "preview-cloud-tools")]
        Some(tool @ (crate::main_program::ToolUsage::ParallelCopyGCSDirectoryIntoHDFSSpark
            | crate::main_program::ToolUsage::FuncotatorDataSourceDownloader)) => read_tool_temp(tool)?,
        #[cfg(feature = "preview-file-tools")]
        Some(tool @ (crate::main_program::ToolUsage::HtsgetReader
            | crate::main_program::ToolUsage::DownsampleByDuplicateSet)) => read_tool_temp(tool)?,
        #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
        Some(tool @ crate::main_program::ToolUsage::FilterAlignmentArtifacts) => read_tool_temp(tool)?,
        Some(tool @ (crate::main_program::ToolUsage::LocalAssembler
            | crate::main_program::ToolUsage::GroundTruthReadsBuilder
            | crate::main_program::ToolUsage::FlowPairHMMAlignReadsToHaplotypes
            | crate::main_program::ToolUsage::MergeMutect2CallsWithMC3
            | crate::main_program::ToolUsage::CompareIntervalLists
            | crate::main_program::ToolUsage::CountBasesInReference
            | crate::main_program::ToolUsage::PrintBGZFBlockInformation
            | crate::main_program::ToolUsage::DumpTabixIndex
            | crate::main_program::ToolUsage::PrintFileDiagnostics
            | crate::main_program::ToolUsage::CRAMIssue8768Detector
            | crate::main_program::ToolUsage::SplitCRAM
            | crate::main_program::ToolUsage::CreateHadoopBamSplittingIndex
            | crate::main_program::ToolUsage::GatherVcfsCloud
            | crate::main_program::ToolUsage::IndexFeatureFile
            | crate::main_program::ToolUsage::ConvertHeaderlessHadoopBamShardToBam
            | crate::main_program::ToolUsage::CheckReferenceCompatibility)) => read_tool_temp(tool)?,
        _ => crate::command_line_program_native::checkedTempPath(scalarGATKPath(parsed, "tmp-dir"))?,
    };
    withCheckedTempPath(parsed, level, temp.as_deref(), execute)
}

pub(crate) fn withCheckedTempPath(
    parsed: &ParsedArguments<'_>,
    level: crate::gkl_bgzf::Level,
    temp: Option<&Path>,
    execute: impl FnOnce(Option<&Path>) -> HtsResult<()>,
) -> HtsResult<()> {
    crate::gkl_bgzf::with_temp_path(
        level,
        parsed.get("use-jdk-deflater") == Some("true"),
        temp,
        || {
            #[cfg(feature = "apache-bzip2")]
            if parsed
                .get("output")
                .is_some_and(|s| writesCRAM(Path::new(s)))
            {
                use ruhtsjdk::htsjdk::samtools::cram::compression::BZIP2ExternalCompressor;
                use rupicard_commons_compress::BZip2CompressorOutputStream;
                // HTSJDK's CRAM writer stays on this thread until close.
                return BZIP2ExternalCompressor::with_encoder(
                    BZip2CompressorOutputStream::compress,
                    || execute(temp),
                );
            }
            execute(temp)
        },
    )
}
