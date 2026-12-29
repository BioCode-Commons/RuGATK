//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use crate::{count_variants, variants_to_table};

/// Version fields from the checksum-locked GATK 4.7.0.0 release manifest.
const VERSION_LINES: [&str; 3] = [
    "The Genome Analysis Toolkit (GATK) v4.7.0.0",
    "HTSJDK Version: 5.0.0",
    "Picard Version: 3.5.0",
];

#[allow(non_snake_case)]
fn printVersionInfo() {
    for line in VERSION_LINES {
        println!("{line}");
    }
}

/// Pinned per-tool usage text, with hidden arguments added on request.
#[cfg(feature = "jvm-free")]
#[derive(Clone, Copy)]
pub(crate) enum ToolUsage {
    GermlineCNV(&'static str),
    CheckReferenceCompatibility,
    FlowPairHMMAlignReadsToHaplotypes,
    GroundTruthReadsBuilder,
    MergeMutect2CallsWithMC3,
    #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
    ExampleMultiFeatureWalker,
    CompareIntervalLists,
    CountBasesInReference,
    CountReads,
    CountBases,
    FlagStat,
    GetSampleName,
    IndexFeatureFile,
    #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
    FilterAlignmentArtifacts,
    #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
    HtsgetReader,
    #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
    DownsampleByDuplicateSet,
    PrintReadsHeader,
    #[cfg(feature = "preview-cloud-tools")]
    ParallelCopyGCSDirectoryIntoHDFSSpark,
    #[cfg(feature = "preview-cloud-tools")]
    FuncotatorDataSourceDownloader,
    PrintBGZFBlockInformation,
    ConvertHeaderlessHadoopBamShardToBam,
    #[cfg(feature = "gkl-bgzf")]
    VariantAnnotator,
    #[cfg(not(feature = "htsjdk-jni"))]
    VCFComparator,
}

#[cfg(feature = "jvm-free")]
impl ToolUsage {
    pub(crate) const DETERMINE_GERMLINE_CONTIG_PLOIDY: Self = Self::GermlineCNV(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/DetermineGermlineContigPloidy.usage.txt"
    )));
    pub(crate) const GERMLINE_CNV_CALLER: Self = Self::GermlineCNV(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/GermlineCNVCaller.usage.txt"
    )));
    pub(crate) const POSTPROCESS_GERMLINE_CNV_CALLS: Self = Self::GermlineCNV(include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/PostprocessGermlineCNVCalls.usage.txt"
    )));

    pub(crate) fn text(self) -> &'static str {
        match self {
            Self::GermlineCNV(text) => text,
            Self::GroundTruthReadsBuilder => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/groundtruth/GroundTruthReadsBuilder.usage.txt"
            )),
            Self::CheckReferenceCompatibility => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/reference/CheckReferenceCompatibility.usage.txt"
            )),
            Self::FlowPairHMMAlignReadsToHaplotypes => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/featuremapping/FlowPairHMMAlignReadsToHaplotypes.usage.txt"
            )),
            Self::MergeMutect2CallsWithMC3 => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/validation/MergeMutect2CallsWithMC3.usage.txt"
            )),
            #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
            Self::ExampleMultiFeatureWalker => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/examples/ExampleMultiFeatureWalker.usage.txt"
            )),
            Self::CompareIntervalLists => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/CompareIntervalLists.usage.txt"
            )),
            Self::CountBasesInReference => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/fasta/CountBasesInReference.usage.txt"
            )),
            Self::CountReads => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/CountReads.usage.txt"
            )),
            Self::CountBases => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/CountBases.usage.txt"
            )),
            Self::FlagStat => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/FlagStat.usage.txt"
            )),
            Self::GetSampleName => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/GetSampleName.usage.txt"
            )),
            Self::IndexFeatureFile => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/IndexFeatureFile.usage.txt"
            )),
            #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
            Self::FilterAlignmentArtifacts => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/realignmentfilter/FilterAlignmentArtifacts.usage.txt"
            )),
            #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
            Self::HtsgetReader => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/HtsgetReader.usage.txt"
            )),
            #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
            Self::DownsampleByDuplicateSet => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/consensus/DownsampleByDuplicateSet.usage.txt"
            )),
            Self::PrintReadsHeader => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/PrintReadsHeader.usage.txt"
            )),
            #[cfg(feature = "preview-cloud-tools")]
            Self::ParallelCopyGCSDirectoryIntoHDFSSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/ParallelCopyGCSDirectoryIntoHDFSSpark.usage.txt"
            )),
            #[cfg(feature = "preview-cloud-tools")]
            Self::FuncotatorDataSourceDownloader => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/funcotator/FuncotatorDataSourceDownloader.usage.txt"
            )),
            Self::PrintBGZFBlockInformation => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/PrintBGZFBlockInformation.usage.txt"
            )),
            Self::ConvertHeaderlessHadoopBamShardToBam => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/ConvertHeaderlessHadoopBamShardToBam.usage.txt"
            )),
            #[cfg(feature = "gkl-bgzf")]
            Self::VariantAnnotator => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/annotator/VariantAnnotator.usage.txt"
            )),
            #[cfg(not(feature = "htsjdk-jni"))]
            Self::VCFComparator => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/VCFComparator.usage.txt"
            )),
        }
    }

    pub(crate) fn print_parse_error_usage(self) {
        if !matches!(self, Self::GermlineCNV(_)) {
            eprintln!("{}", self.text());
        }
    }

    /// After plugin resolution, neither header command has an active read
    /// filter with conditional arguments.
    #[cold]
    pub(crate) fn print_header_argument_error_usage(self, class: &str) {
        if class.ends_with("$MissingArgument") {
            if let Some((common, _)) = self.text().split_once("Conditional Arguments for readFilter:\n\n") {
                eprintln!("{common}");
                return;
            }
        }
        self.print_parse_error_usage();
    }

    /// Main.mainEntry prints getUsage() for CommandLineException. At interval
    /// resolution Barclay has already dropped arguments of inactive plugins.
    /// The default WellformedReadFilter has no conditional arguments.
    #[cold]
    pub(crate) fn print_read_interval_error_usage(
        self,
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
        error: &crate::failure::Failure,
    ) {
        if error.0 == 1 {
            self.print_read_filter_usage(args);
        }
    }

    #[cold]
    fn print_read_filter_usage(
        self,
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) {
        use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
        const FILTERS: &str = "Conditional Arguments for readFilter:\n\n";
        const OWNER: &str = "Valid only if \"";
        let Some((common, groups)) = self.text().split_once(FILTERS) else {
            return self.print_parse_error_usage();
        };
        let enabled = args.getUserEnabledReadFilterNames();
        let inverted = args.getUserEnabledInvertedReadFilterNames();
        let defaults: &[&str] = match self {
            #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
            Self::FilterAlignmentArtifacts if !args.getDisableToolDefaultReadFilters() => {
                crate::filter_alignment_artifacts::getDefaultReadFilters()
            }
            _ => &[],
        };
        if enabled.is_empty() && inverted.is_empty() && defaults.is_empty() {
            eprintln!("{common}");
            return;
        }
        let mut text = common.to_owned();
        let mut heading = FILTERS;
        for group in groups.split(OWNER).skip(1) {
            let Some((name, _)) = group.split_once('"') else { continue };
            if enabled.iter().chain(inverted).any(|item| item == name)
                || (defaults.contains(&name) && !args.getUserDisabledReadFilterNames().iter().any(|item| item == name))
            {
                text.push_str(heading);
                heading = "";
                text.push_str(OWNER);
                text.push_str(group);
            }
        }
        eprintln!("{text}");
    }

    /// Barclay returns before required checks and CommandLineProgram startup.
    /// Only a version request discovered during parsing (e.g. an arguments
    /// file) reaches this branch. Main handles raw version flags separately.
    pub(crate) fn handle_special_arguments(
        self,
        parsed: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> crate::failure::HtsResult<bool> {
        let help = parsed.get("help") == Some("true");
        if !help && parsed.get("version") == Some("true") {
            eprintln!("Version:4.7.0.0");
        } else {
            // Both the bundled help and gCNV execution use release defaults.
            // Main loads the raw command line before Barclay expands argument
            // files. Leave expanded values and explicit nulls to the formatter.
            if matches!(self, Self::GermlineCNV(_)) {
                if let Some(key) = crate::config_factory_native::firstNonDefaultSetting() {
                    return Err(crate::failure::Failure(
                        69,
                        format!("The JVM-free gCNV tools do not support a non-default value for {key}."),
                    ));
                }
            }
            if !help {
                return Ok(false);
            }
            if matches!(self, Self::FlowPairHMMAlignReadsToHaplotypes) && parsed.get("showHidden") == Some("true") {
                eprint!("{}", include_str!(concat!(
                    env!("CARGO_MANIFEST_DIR"),
                    "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/featuremapping/FlowPairHMMAlignReadsToHaplotypes.hidden.usage.txt"
                )));
                println!("Tool returned:\n0");
                return Ok(true);
            }
            #[cfg(not(feature = "htsjdk-jni"))]
            if matches!(self, Self::VCFComparator) && parsed.get("showHidden") == Some("true") {
                // VCFComparator has one @Hidden argument, between output and pedigree.
                const HIDDEN: &str = "--output-warnings <GATKPath>  Output warnings to a file, useful for testing  Default value: null. \n\n";
                if let Some((before, after)) = self.text().split_once("--pedigree,") {
                    eprint!("{before}{HIDDEN}--pedigree,{after}");
                    println!("Tool returned:\n0");
                    return Ok(true);
                }
            }
            eprint!("{}", self.text());
        }
        println!("Tool returned:\n0");
        Ok(true)
    }
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub fn getToolDeprecationMessage(toolName: &str) -> Option<String> {
    crate::deprecated_tools_registry::DeprecatedToolsRegistry::getToolDeprecationInfo(toolName)
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn print_version_to_system_out(env: &mut jni::JNIEnv) -> crate::reference_types::HtsResult<()> {
    let out = env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?.l()?;
    use crate::runtime_utils;
    let name = runtime_utils::getToolkitName(env)?;
    let version = runtime_utils::getVersion(env)?;
    let first = env.new_string(format!("{name} v{version}"))?;
    env.call_method(&out, "println", "(Ljava/lang/String;)V", &[(&first).into()])?;
    if let Some(attrs) = runtime_utils::getManifest(env)? {
        for (label, key) in [("HTSJDK", "htsjdk-Version"), ("Picard", "Picard-Version")] {
            let value = runtime_utils::attribute(env, &attrs, key)?;
            let line = env.new_string(format!("{label} Version: {value}"))?;
            env.call_method(&out, "println", "(Ljava/lang/String;)V", &[(&line).into()])?;
        }
    }
    Ok(())
}

/// Main.setupConfigAndExtractProgram initializes configuration even when
/// the request returns before a tool is instantiated. Normal dispatch leaves
/// the configuration scope to the tool so no file is loaded twice.
#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn globalRequest(
    argv: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    let first = argv.first().and_then(|arg| arg.as_ref().to_str());
    globalRequestFor(first, argv)
}

// A library call already has the command name separately. Its first option
// is not the command, and --help there requests that tool's own usage.
#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn namedRequest(
    name: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    globalRequestFor(Some(name), args).or_else(|| toolHelp(name, args))
}

/// Library callers pass the tool name separately from the command arguments.
#[cfg(feature = "jvm-free")]
pub(crate) fn run_named<T: AsRef<std::ffi::OsStr>>(
    name: &str,
    args: &[T],
    run: impl FnOnce(&[T]) -> ExitCode,
) -> ExitCode {
    match namedRequest(name, args) {
        Some(status) => crate::variant_walker::native::report(status),
        None => run(args),
    }
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
fn globalRequestFor(
    first: Option<&str>,
    argv: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    let help = (first.is_none() && argv.is_empty()) || matches!(first, Some("-h" | "--help"));
    let version = !help && argv.iter().any(|arg| {
        let value = arg.as_ref();
        value == "--version" || value == "-version"
    });
    if !help && !version && first != Some("--gatk-config-file") {
        return None;
    }

    use crate::variant_walker::native::user;
    let _config = match crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(argv) {
        Ok(scope) => scope,
        Err(error) => return Some(Err(error)),
    };
    if help {
        usage::printUsage(std::io::stdout());
    } else if version {
        printVersionInfo();
    } else {
        // A configuration option in the command slot does not select a
        // program. Other names may be real tools absent from this build.
        usage::printUsage(std::io::stderr());
        return Some(Err(user("'--gatk-config-file' is not a valid command.\n")));
    }
    Some(Ok(()))
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn handleGlobalRequest(argv: &[std::ffi::OsString]) -> Option<ExitCode> {
    globalRequest(argv).map(crate::variant_walker::native::report)
}

/// Ordinary command lines do not load the usage pages or parse arguments twice.
/// A help request still goes through Barclay. An unknown switch must fail even
/// when help is present, while a missing required input must not start a walker.
#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn toolHelp(
    name: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    if !args.iter().any(|arg| matches!(arg.as_ref().to_str(), Some("-h" | "--h" | "-help" | "--help"))) {
        return None;
    }
    renderToolHelp(name, args)
}

#[cfg(feature = "jvm-free")]
#[cold]
#[allow(non_snake_case)]
fn renderToolHelp(
    name: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, CommandLineArgumentParser};

    fn page(name: &str, show_hidden: bool) -> Option<&'static str> {
        include!(concat!(env!("OUT_DIR"), "/tool_usage.rs"))
    }

    let standard = page(name, false)?;
    let complete = page(name, true)?;
    let args = args.iter().map(|arg| arg.as_ref().to_str().map(str::to_owned)).collect::<Option<Vec<_>>>()?;
    let _config = match crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(&args) {
        Ok(scope) => scope,
        Err(error) => return Some(Err(error)),
    };
    if crate::config_factory_native::firstNonDefaultSetting().is_some() {
        return None;
    }

    // Only option names, aliases and Boolean arity are needed before
    // Barclay returns for help. Use the pinned release's unabridged option
    // declarations, including hidden options, not examples in the preamble.
    let (_, declarations) = complete.split_once("Version:4.7.0.0\n")?;
    let specs: Vec<_> = declarations.lines().filter_map(|line| {
        let (aliases, rest) = line.strip_prefix("--")?.split_once(" <")?;
        if aliases.contains(' ') {
            return None;
        }
        let (long, short) = aliases.split_once(",-").unwrap_or((aliases, ""));
        Some(ArgumentSpec::new(long, short, rest.starts_with("Boolean>"), false))
    }).collect();
    let parsed = match CommandLineArgumentParser::new(&specs).parseArguments(&args) {
        Ok(parsed) => parsed,
        Err(error) => {
            eprintln!("{standard}");
            return Some(Err(crate::failure::Failure(1, error.to_string())));
        }
    };
    if parsed.get("help") != Some("true") {
        return None;
    }
    let text = if parsed.get("showHidden") == Some("true") { complete } else { standard };
    eprint!("{text}");
    println!("Tool returned:\n0");
    Some(Ok(()))
}

/// The read worker and the main CLI share the same native commands. Their
/// arguments still go through Main's version and help dispatch before use.
#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
pub(crate) fn readTool(name: &str) -> Option<fn(&[std::ffi::OsString]) -> ExitCode> {
    use crate::read_walker_native::sam::SAMWriterReadWalker;
    Some(match name {
        "CountReads" => |args| crate::read_walker_native::run_os("CountReads", args),
        "CountBases" => |args| crate::read_walker_native::run_os("CountBases", args),
        "FlagStat" => |args| crate::read_walker_native::run_os("FlagStat", args),
        "GetSampleName" => crate::get_sample_name_native::run_os,
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        "DownsampleByDuplicateSet" => crate::downsample_by_duplicate_set::run_os,
        "PrintReadsHeader" => |args| crate::print_reads_header_native::COMMAND.run_os(args),
        "PrintReads" => crate::print_reads_native::PrintReads::run_os,
        "UnmarkDuplicates" => crate::unmark_duplicates_native::UnmarkDuplicates::run_os,
        "AddOriginalAlignmentTags" => crate::add_original_alignment_tags_native::AddOriginalAlignmentTags::run_os,
        "FixMisencodedBaseQualityReads" => crate::fix_misencoded_base_quality_reads_native::FixMisencodedBaseQualityReads::run_os,
        "RevertBaseQualityScores" => crate::revert_base_quality_scores_native::RevertBaseQualityScores::run_os,
        "SplitReads" => crate::split_reads_native::run_os,
        _ => return None,
    })
}

#[allow(non_snake_case)]
pub fn mainEntry() -> ExitCode {
    #[cfg(not(feature = "jvm-free"))]
    if env::var_os("RUGATK_BACKEND").is_some_and(|backend| backend == "jvm-free") {
        eprintln!("RUGATK_BACKEND=jvm-free requires a JVM-free RuGATK executable");
        return ExitCode::from(69);
    }
    let argv: Vec<_> = env::args_os().skip(1).collect();
    #[cfg(feature = "jvm-free")]
    if let Some(status) = handleGlobalRequest(&argv) {
        return status;
    }
    let Some((tool, args)) = argv.split_first() else {
        eprintln!("Usage: gatk-rs <tool> [arguments]\nUse --list to see native tools.");
        return ExitCode::FAILURE;
    };
    let Some(tool) = tool.to_str() else {
        eprintln!("Unknown native tool");
        return ExitCode::FAILURE;
    };
    // A JVM-free executable can only dispatch tools that have a native entry.
    // Use the same ordered registry for --list and for the dispatch guard.
    #[cfg(feature = "jvm-free")]
    {
        use crate::read_walker_native::sam::SAMWriterReadWalker;
        use usage::{TOOLS, toolNames};
        if args.is_empty() && tool == "--list" {
            println!("{}", toolNames());
            return ExitCode::SUCCESS;
        }
        #[cfg(feature = "native-picard")]
        if let Some(name) = usage::picardTool(tool) {
            let _config = match crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(&argv) {
                Ok(scope) => scope,
                Err(error) => return crate::variant_walker::native::report(Err(error)),
            };
            return crate::picard_command_line_program_executor::instanceMain(name, argv.into_iter().skip(1));
        }
        if !TOOLS.iter().any(|info| info.name == tool) {
            if let Some(message) = getToolDeprecationMessage(tool) {
                // Show only commands that can run in this build, as --help does.
                eprintln!("{}", toolNames());
                return crate::variant_walker::native::report(Err(
                    crate::variant_walker::native::user(message),
                ));
            }
            eprintln!("{tool} is not available in the JVM-free build");
            return ExitCode::from(69);
        }
        if let Some(result) = toolHelp(tool, args) {
            return crate::variant_walker::native::report(result);
        }
        if let Some(run) = readTool(tool) {
            return run(args);
        }
        match tool {
            #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
            "FilterAlignmentArtifacts" => return crate::filter_alignment_artifacts::run_os(args),
            "AnnotateIntervals" => return crate::annotate_intervals::run_os(args),
            "PreprocessIntervals" => return crate::preprocess_intervals::run_os(args),
            "ApplyVQSR" => return crate::apply_vqsr::run_os(args),
            "VCFComparator" => return crate::vcf_comparator::run_os(args),
            "VariantRecalibrator" => return crate::variant_recalibrator::run_os(args),
            "ExtractVariantAnnotations" => return crate::extract_variant_annotations::run_os(args),
            "NVScoreVariants" => return crate::nv_score_variants::run_os(args),
            "ScoreVariantAnnotations" => return crate::score_variant_annotations::run_os(args),
            "TrainVariantAnnotationsModel" => return crate::train_variant_annotations_model::run_os(args),
            "ValidateBasicSomaticShortMutations" => return crate::validate_basic_somatic_short_mutations::run_os(args),
            "AnnotateVcfWithBamDepth" => return crate::annotate_vcf_with_bam_depth::run_cli_os(args),
            "FilterIntervals" => return crate::filter_intervals::run_os(args),
            "CalculateMixingFractions" => return crate::calculate_mixing_fractions::run_cli_os(args),
            "PrintBGZFBlockInformation" => return crate::print_bgzf_block_information::run_native_os(args),
            "CollectReadCounts" => return crate::collect_read_counts::run_os(args),
            "ConvertHeaderlessHadoopBamShardToBam" => return crate::convert_headerless_hadoop_bam_shard_to_bam::run_cli_os(args),
            "CreateHadoopBamSplittingIndex" => return crate::create_hadoop_bam_splitting_index::run_cli_os(args),
            "DetermineGermlineContigPloidy" => return crate::determine_germline_contig_ploidy::run_os(args),
            "GermlineCNVCaller" => return crate::germline_cnv_caller::run_os(args),
            "PostprocessGermlineCNVCalls" => return crate::postprocess_germline_cnv_calls::run_os(args),
            "DenoiseReadCounts" => return crate::denoise_read_counts::run_os(args),
            "PlotDenoisedCopyRatios" => return crate::plot_denoised_copy_ratios::run_os(args),
            "PlotModeledSegments" => return crate::plot_modeled_segments::run_os(args),
            "CreateReadCountPanelOfNormals" => return crate::create_read_count_panel_of_normals::run_os(args),
            "SplitNCigarReads" => return crate::split_n_cigar_reads::run_os(args),
            "ASEReadCounter" => return crate::ase_read_counter::run_os(args),
            "MethylationTypeCaller" => return crate::methylation_type_caller::run_os(args),
            "DepthOfCoverage" => return crate::depth_of_coverage::run_os(args),
            "CallableLoci" => return crate::callable_loci::run_os(args),
            "CheckPileup" => return crate::check_pileup::run_os(args),
            "Pileup" => return crate::pileup::run_os(args),
            "HaplotypeBasedVariantRecaller" => return crate::haplotype_based_variant_recaller::HaplotypeBasedVariantRecaller::run_os(args),
            "FlowPairHMMAlignReadsToHaplotypes" => return crate::flow_pair_hmm_align_reads_to_haplotypes_native::run_os(args),
            "ClipReads" => return crate::clip_reads::run_os(args),
            "ApplyBQSR" => return crate::apply_bqsr::ApplyBQSR::run_os(args),
            "AnalyzeCovariates" => return crate::analyze_covariates::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "ComposeSTRTableFile" => return crate::compose_str_table_file::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CalibrateDragstrModel" => return crate::calibrate_dragstr_model::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "VariantEval" => return crate::variant_eval::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "AlleleFrequencyQC" => return crate::variant_eval::allele_frequency_qc::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CalculateGenotypePosteriors" => return crate::calculate_genotype_posteriors::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SelectVariants" => return crate::select_variants_native::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "VariantAnnotator" => return crate::variant_annotator::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVAnnotate" => return crate::sv_annotate::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVConcordance" => return crate::sv_concordance::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "GroupedSVCluster" => return crate::grouped_sv_cluster::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVCluster" => return crate::sv_cluster::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "JointGermlineCNVSegmentation" => return crate::joint_germline_cnv_segmentation::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "FilterFuncotations" => return crate::filter_funcotations::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "FuncotateSegments" => return crate::funcotate_segments::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "Funcotator" => return crate::funcotate_segments::variant::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SVStratify" => return crate::sv_stratify::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CombineGVCFs" => return crate::combine_gvcfs::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "GnarlyGenotyper" => return crate::gnarly_genotyper::run_os(args),
            "BaseRecalibrator" => return crate::base_recalibrator::native::run_os(args),
            "GatherBQSRReports" => return crate::gather_bqsr_reports::run_os(args),
            "CheckReferenceCompatibility" => return crate::check_reference_compatibility::run_os(args),
            #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
            "ExampleMultiFeatureWalker" => return crate::example_multi_feature_walker::run_os(args),
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "BwaSpark" => return crate::bwa_spark::run_os::<crate::bwa_spark::BwaSpark>(args),
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "BwaAndMarkDuplicatesPipelineSpark" => return crate::bwa_spark::run_os::<crate::bwa_and_mark_duplicates_pipeline_spark::BwaAndMarkDuplicatesPipelineSpark>(args),
            #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "BwaMemIndexImageCreator" => return crate::bwa_mem_index_image_creator::run_os(args),
            "CompareReferences" => return crate::compare_references::run_os(args),
            "LeftAlignIndels" => return crate::left_align_indels::LeftAlignIndels::run_os(args),
            "GtfToBed" => return crate::gtf_to_bed::run_os(args),
            "AddFlowSNVQuality" => return crate::add_flow_snv_quality_native::AddFlowSNVQuality::run_os(args),
            "GroundTruthScorer" => return crate::ground_truth_scorer::GroundTruthScorer::run_os(args),
            "GroundTruthReadsBuilder" => return crate::ground_truth_reads_builder::GroundTruthReadsBuilder::run_os(args),
            "FlowFeatureMapper" => return crate::flow_feature_mapper::FlowFeatureMapper::run_os(args),
            "AddFlowBaseQuality" => return crate::add_flow_base_quality::AddFlowBaseQuality::run_os(args),
            "ReadAnonymizer" => return crate::read_anonymizer::ReadAnonymizer::run_os(args),
            "CollectAllelicCounts" => return crate::collect_allelic_counts::run_os(args),
            #[cfg(feature = "preview-cloud-tools")]
            "ParallelCopyGCSDirectoryIntoHDFSSpark" => return crate::parallel_copy_gcs_directory_into_hdfs_spark::run_os(args),
            #[cfg(feature = "preview-cloud-tools")]
            "FuncotatorDataSourceDownloader" => return crate::funcotator_data_source_downloader::run_os(args),
            "CollectAllelicCountsSpark" => return crate::collect_allelic_counts_spark::run_os(args),
            "CountReadsSpark" | "CountBasesSpark" | "CountVariantsSpark" | "FlagStatSpark" | "PrintVariantsSpark"
            | "PrintReadsSpark" | "SortSamSpark" | "RevertSamSpark"
            | "MarkDuplicatesSpark" | "CompareDuplicatesSpark" | "PileupSpark"
            | "ExtractOriginalAlignmentRecordsByNameSpark"

            | "CalcMetadataSpark" | "ExtractSVEvidenceSpark"
            | "ApplyBQSRSpark"
            | "BaseRecalibratorSpark"
            | "BQSRPipelineSpark"
            | "CollectQualityYieldMetricsSpark" | "CollectInsertSizeMetricsSpark" | "CollectMultipleMetricsSpark"
            | "MeanQualityByCycleSpark"
            | "QualityScoreDistributionSpark" | "CollectBaseDistributionByCycleSpark" =>
                return crate::gatk_spark_tool::run_os(tool,args),
            "ConvertCountsToDepthFile" => return crate::convert_counts_to_depth_file::run_os(args),
            "PrintReadCounts" => return crate::print_read_counts::run_os(args),
            "CollectSVEvidence" => return crate::collect_sv_evidence::run_os(args),
            "SiteDepthtoBAF" => return crate::site_depth_to_baf::run_os(args),
            "GeneExpressionEvaluation" => return crate::gene_expression_evaluation::run_os(args),
            "PrintSVEvidence" => return crate::print_sv_evidence::run_os(args),
            "CondenseDepthEvidence" => return crate::condense_depth_evidence::run_os(args),
            "CallCopyRatioSegments" => return crate::call_copy_ratio_segments::run_os(args),
            "ModelSegments" => return crate::model_segments::run_os(args),
            "CombineSegmentBreakpoints" => return crate::combine_segment_breakpoints::run_os(args),
            "TagGermlineEvents" => return crate::tag_germline_events::run_os(args),
            "MergeAnnotatedRegions" => return crate::merge_annotated_regions::run_os(args),
            "MergeAnnotatedRegionsByAnnotation" => return crate::merge_annotated_regions_by_annotation::run_os(args),
            "CRAMIssue8768Detector" => return crate::cram_issue8768_detector::run_cli_os(args),
            "SplitCRAM" => return crate::split_cram_native::run_os(args),
            "DumpTabixIndex" => return crate::dump_tabix_index_native::run_os(args),
            "GetPileupSummaries" => return crate::get_pileup_summaries_native::run_os(args),
            "GatherPileupSummaries" => return crate::gather_pileup_summaries_native::run_os(args),
            "CalculateContamination" => return crate::calculate_contamination_native::run_os(args),
            "GetNormalArtifactData" => return crate::get_normal_artifact_data_native::run_os(args),
            "GatherNormalArtifactData" => return crate::gather_normal_artifact_data_native::run_os(args),
            "MergeMutectStats" => return crate::merge_mutect_stats_native::run_os(args),
            "ShiftFasta" => return crate::shift_fasta_native::run_os(args),
            "GatherTranches" => return crate::gather_tranches_native::run_os(args),
            "FilterVariantTranches" => return crate::filter_variant_tranches_native::run_os(args),
            "RemoveNearbyIndels" => return crate::remove_nearby_indels_native::run_os(args),
            "UpdateVCFSequenceDictionary" => return crate::update_vcf_sequence_dictionary_native::run_os(args),
            "AnnotateVcfWithExpectedAlleleFraction" => return crate::annotate_expected_allele_fraction_native::run_os(args),
            "MTLowHeteroplasmyFilterTool" => return crate::mt_low_heteroplasmy_filter_native::run_os(args),
            "NuMTFilterTool" => return crate::numt_filter_tool_native::run_os(args),
            "CreateSomaticPanelOfNormals" => return crate::create_somatic_panel_of_normals_native::run_os(args),
            "CalculateAverageCombinedAnnotations" => return crate::calculate_average_combined_annotations_native::run_os(args),
            "ValidateVariants" => return crate::validate_variants_native::run_os(args),
            "LeftAlignAndTrimVariants" => return crate::left_align_and_trim_variants_native::run_os(args),
            "VariantsToTable" => return crate::variants_to_table_native::run_os(args),
            "CompareIntervalLists" => return crate::compare_interval_lists_native::run_os(args),
            "SplitIntervals" => return crate::split_intervals_native::run_os(args),
            "LearnReadOrientationModel" => return crate::learn_read_orientation_model_native::run_os(args),
            "CollectF1R2Counts" => return crate::collect_f1r2_counts::run_os(args),
            "VariantFiltration" => return crate::variant_filtration::run_os(args),
            "PrintFileDiagnostics" => return crate::print_file_diagnostics_native::run_os(args),
            #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
            "HtsgetReader" => return crate::htsget_reader::run_os(args),
            "CompareBaseQualities" => return crate::compare_base_qualities::run_cli_os(args),
            "PrintDistantMates" => return crate::print_distant_mates::run_cli_os(args),
            "GatherVcfsCloud" => return crate::gather_vcfs_cloud::run_cli_os(args),
            "TransferReadTags" => return crate::transfer_read_tags::run_cli_os(args),
            "PostProcessReadsForRSEM" => return crate::post_process_reads_for_rsem::run_cli_os(args),
            "FastaReferenceMaker" => return crate::fasta_reference_maker::run_os(args),
            "FastaAlternateReferenceMaker" => return crate::fasta_alternate_reference_maker::run_os(args),
            _ => {}
        }
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintBGZFBlockInformation" {
        return crate::print_bgzf_block_information::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CalculateContamination" {
        return crate::calculate_contamination_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GetNormalArtifactData" {
        return crate::get_normal_artifact_data_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GetPileupSummaries" {
        return crate::get_pileup_summaries_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "ReblockGVCF" {
        return crate::reblock_gvcf::cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "LearnReadOrientationModel" {
        return crate::learn_read_orientation_model_cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni",feature = "jdk-math"))]
    if tool == "AddFlowSNVQuality" {
        return crate::add_flow_snv_quality_cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    if tool == "FlowPairHMMAlignReadsToHaplotypes" {
        return crate::flow_pair_hmm_align_reads_to_haplotypes::cli::run_os(args);
    }
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    if tool=="HaplotypeCaller" {
        return crate::haplotype_caller_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GenotypeGVCFs" {
        return crate::genotype_gvcfs_cli::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GenomicsDBImport" {
        return crate::genomicsdb_import_cli::run_os(args);
    }
    #[cfg(all(feature = "native-import-cli", not(feature = "htsjdk-jni")))]
    if tool == "GenomicsDBImport" || (cfg!(feature = "jvm-free") && tool == "GenotypeGVCFs") {
        let user_error = |message: &str| {
            eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {message}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
        };
        let parsed = match crate::joint_arguments::parse_os(tool, args) {
            Ok(parsed) => parsed,
            Err(error) => {
                if matches!(error, crate::joint_arguments::ArgumentError::User(_)) {
                    user_error(&error.to_string());
                } else {
                    eprintln!("{error}");
                }
                return ExitCode::from(error.exit_code());
            }
        };
        if matches!(parsed.action, crate::joint_arguments::Action::Version) {
            printVersionInfo();
            return ExitCode::SUCCESS;
        }
        let result = match tool {
            #[cfg(feature = "jvm-free")]
            "GenotypeGVCFs" => crate::genotype_gvcfs_native::run(&parsed),
            _ => crate::genomicsdb_import_native_cli::run(&parsed),
        };
        return match result {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                // A GenomicsDB bootstrap I/O failure has exit code 1 like
                // a command-line error, but has no UserException banner.
                if matches!(error.0, 1 | 2) && !error.1.starts_with("java.io.IOException: ") {
                    user_error(&error.1);
                }else{
                    eprintln!("{error}");
                }
                ExitCode::from(error.0)
            }
        };
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "PrintFileDiagnostics" {
        return crate::print_file_diagnostics::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "DumpTabixIndex" { return crate::dump_tabix_index::run_os(args); }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "SplitCRAM" { return crate::split_cram::run_os(args); }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "CheckReferenceCompatibility" {
        return crate::check_reference_compatibility::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "GatherNormalArtifactData" {
        return crate::gather_normal_artifact_data::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "MergeMutectStats" { return crate::merge_mutect_stats::run_os(args); }
    #[cfg(feature="htsjdk-jni")]
    if tool == "GatherTranches" { return crate::gather_tranches::run_os(args); }
    #[cfg(feature="htsjdk-jni")]
    if tool == "GatherPileupSummaries" {
        return crate::gather_pileup_summaries::run_os(args);
    }
    #[cfg(any(feature = "htsjdk-jni", feature = "jvm-free"))]
    if tool == "CountBasesInReference" {
        return crate::count_bases_in_reference::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if tool == "ShiftFasta" {
        return crate::shift_fasta::run_os(args);
    }
    #[cfg(feature = "htsjdk-jni")]
    if matches!(
        tool,
        "AddOriginalAlignmentTags" | "PrintReadsHeader" | "PrintReads" | "SplitReads" | "UnmarkDuplicates"
            | "FixMisencodedBaseQualityReads" | "RevertBaseQualityScores"
            | "GetSampleName"
            | "CountReads"
            | "CountBases"
            | "FlagStat"
    ) {
        let class = "org.broadinstitute.hellbender.Main";
        let _calls = crate::java_stack_trace::CallerScope::enter(&[
            crate::java_stack_trace::Site::new(class, "main", "Main.java", 306),
            crate::java_stack_trace::Site::new(class, "mainEntry", "Main.java", 209),
            crate::java_stack_trace::Site::new(class, "runCommandLineProgram", "Main.java", 166),
        ]);
        return match tool {
            "CountReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountReads,
                args,
            ),
            "CountBases" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::CountBases,
                args,
            ),
            "FlagStat" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::FlagStat,
                args,
            ),
            "GetSampleName" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::SampleName,
                args,
            ),
            "PrintReads" => crate::print_reads::run_os(args),
            "AddOriginalAlignmentTags" => crate::add_original_alignment_tags::run_os(args),
            "UnmarkDuplicates" => crate::unmark_duplicates::run_os(args),
            "RevertBaseQualityScores" => crate::revert_base_quality_scores::run_os(args),
            "FixMisencodedBaseQualityReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::FixMisencodedBaseQualityReads, args,
            ),
            "SplitReads" => crate::gatk_tool::cli::run_with_args(
                crate::gatk_tool::cli::ReadTool::SplitReads, args,
            ),
            _ => crate::print_reads_header::run_os(args),
        };
    }
    match tool {
        "FilterVariantTranches" => return crate::filter_variant_tranches::run_cli_os(args),
        "MTLowHeteroplasmyFilterTool" => return crate::mt_low_heteroplasmy_filter_tool::run_cli_os(args),
        "CreateSomaticPanelOfNormals" => return crate::create_somatic_panel_of_normals::run_cli_os(args),
        "NuMTFilterTool" => return crate::numt_filter_tool::run_cli_os(args),
        "AnnotateVcfWithExpectedAlleleFraction" => return crate::annotate_vcf_with_expected_allele_fraction::run_cli_os(args),
        "RemoveNearbyIndels" => return crate::remove_nearby_indels::run_cli_os(args),
        "UpdateVCFSequenceDictionary" => return crate::update_vcf_sequence_dictionary::run_cli_os(args),
        _ => {}
    }
    #[cfg(not(feature = "jvm-free"))]
    if !matches!(tool, "-h" | "--help")
        && argv
            .iter()
            .any(|arg| arg == "-version" || arg == "--version")
    {
        #[cfg(feature = "htsjdk-jni")]
        if let Some(class) = picard::registered_class(tool) {
            return picard::run(class, args);
        }
        printVersionInfo();
        return ExitCode::SUCCESS;
    }
    match tool {
        "IndexFeatureFile" => return crate::index_feature_file::run_cli_os(args),
        "ValidateVariants" => return crate::validate_variants::run_cli_os(args),
        "SplitIntervals" => return crate::split_intervals::run_cli_os(args),
        "CalculateAverageCombinedAnnotations" => return crate::calculate_average_combined_annotations::run_cli_os(args),
        "CountFalsePositives" => return crate::count_false_positives::run_cli_os(args),
        #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
        "MergeMutect2CallsWithMC3" => return crate::merge_mutect2_calls_with_mc3::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "Concordance" => return crate::concordance::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "ReferenceBlockConcordance" => return crate::reference_block_concordance::run_cli_os(args),
        #[cfg(all(feature = "native-genotypes", not(feature = "htsjdk-jni")))]
        "EvaluateInfoFieldConcordance" => return crate::evaluate_info_field_concordance::run_cli_os(args),
        "CountVariants" => return count_variants::run_cli_os(args),
        _ => {}
    }
    #[cfg(feature = "htsjdk-jni")]
    if let Some(class) = picard::registered_class(tool) {
        return picard::run(class, args);
    }
    let args: Vec<_> = env::args().skip(2).collect();
    let args = &args[..];
    let result = match tool {
        "CompareIntervalLists" => return crate::compare_interval_lists::run_cli(args),
        "FastaReferenceMaker" => return crate::fasta_reference_maker::run_cli(args),
        "FastaAlternateReferenceMaker" => {
            return crate::fasta_alternate_reference_maker::run_cli(args)
        }
        "CountBasesInReference" => return crate::count_bases_in_reference::run_cli(args),
        "CountReads" | "CountBases" | "FlagStat" | "GetSampleName" => {
            return crate::run_read_cli(tool, args)
        }
        "VariantsToTable" => return variants_to_table::run_cli(args),
        "--list" | "--help" | "-h" if args.is_empty() => {
            const TOOLS: &[&str] = &[
                #[cfg(feature = "htsjdk-jni")]
                "AddOriginalAlignmentTags",
                "AnnotateVcfWithExpectedAlleleFraction",
                "CalculateAverageCombinedAnnotations",
                #[cfg(feature = "htsjdk-jni")]
                "CalculateContamination",
                #[cfg(feature = "htsjdk-jni")]
                "CheckReferenceCompatibility",
                "CompareIntervalLists",
                "CountBases",
                "CountBasesInReference",
                "CountFalsePositives",
                "CountReads",
                "CountVariants",
                "CreateSomaticPanelOfNormals",
                #[cfg(feature = "htsjdk-jni")]
                "DumpTabixIndex",
                "FastaAlternateReferenceMaker",
                "FastaReferenceMaker",
                "FilterVariantTranches",
                "FlagStat",
                #[cfg(feature = "htsjdk-jni")]
                "GatherNormalArtifactData",
                #[cfg(feature = "htsjdk-jni")]
                "GatherPileupSummaries",
                #[cfg(feature = "htsjdk-jni")]
                "GatherTranches",
                #[cfg(any(feature = "htsjdk-jni", feature = "native-import-cli"))]
                "GenomicsDBImport",
                #[cfg(feature = "htsjdk-jni")]
                "GenotypeGVCFs",
                #[cfg(all(feature = "htsjdk-jni",feature = "jdk-math"))]
                "AddFlowSNVQuality",
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                "FlowPairHMMAlignReadsToHaplotypes",
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                "HaplotypeCaller",
                #[cfg(feature = "htsjdk-jni")]
                "LearnReadOrientationModel",
                #[cfg(feature = "htsjdk-jni")]
                "ReblockGVCF",
                #[cfg(feature = "htsjdk-jni")]
                "GetNormalArtifactData",
                #[cfg(feature = "htsjdk-jni")]
                "GetPileupSummaries",
                "GetSampleName",
                "IndexFeatureFile",
                "MTLowHeteroplasmyFilterTool",
                #[cfg(feature = "htsjdk-jni")]
                "MergeMutectStats",
                "NuMTFilterTool",
                #[cfg(feature = "htsjdk-jni")]
                "PrintBGZFBlockInformation",
                #[cfg(feature = "htsjdk-jni")]
                "FixMisencodedBaseQualityReads",
                #[cfg(feature = "htsjdk-jni")]
                "PrintFileDiagnostics",
                #[cfg(feature = "htsjdk-jni")]
                "PrintReads",
                #[cfg(feature = "htsjdk-jni")]
                "PrintReadsHeader",
                #[cfg(feature = "htsjdk-jni")]
                "RevertBaseQualityScores",
                #[cfg(feature = "htsjdk-jni")]
                "ShiftFasta",
                #[cfg(feature = "htsjdk-jni")]
                "SplitCRAM",
                #[cfg(feature = "htsjdk-jni")]
                "SplitIntervals",
                #[cfg(feature = "htsjdk-jni")]
                "SplitReads",
                #[cfg(feature = "htsjdk-jni")]
                "UnmarkDuplicates",
                "RemoveNearbyIndels",
                "UpdateVCFSequenceDictionary",
                "ValidateVariants",
                "VariantsToTable",
            ];
            println!("{}", TOOLS.join("\n"));
            #[cfg(feature = "htsjdk-jni")]
            for name in picard::registered_names() {
                println!("{name}");
            }
            Ok(())
        }
        _ if tool.starts_with('-') => {
            let message = format!("'{tool}' is not a valid command.\n");
            eprintln!("***********************************************************************\n\nA USER ERROR has occurred: {message}\n\n***********************************************************************\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            return ExitCode::from(2);
        }
        _ => Err(format!("unknown native tool or option: {tool}")),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("{message}");
            ExitCode::FAILURE
        }
    }
}

// Main.extractCommandLineProgram asks the caller's context ClassLoader for the program packages.
// The original empty package directory is retained in the locked JAR so a host's delegation
// policy can expose or hide the native GATK namespace as it does the original Java namespace.
#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn discoverProgramPackage(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let finder = env.new_object(
        "org/broadinstitute/barclay/argparser/ClassFinder",
        "()V",
        &[],
    )?;
    let system = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let name = env.new_string("picard.cmdline.CommandLineProgram")?;
    let base = env
        .call_static_method(
            "java/lang/Class",
            "forName",
            "(Ljava/lang/String;ZLjava/lang/ClassLoader;)Ljava/lang/Class;",
            &[(&name).into(), false.into(), (&system).into()],
        )?
        .l()?;
    for package in ["org.broadinstitute.hellbender", "picard"] {
        let package = env.new_string(package)?;
        env.call_method(
            &finder,
            "find",
            "(Ljava/lang/String;Ljava/lang/Class;)V",
            &[(&package).into(), (&base).into()],
        )?;
    }

    let thread = env
        .call_static_method(
            "java/lang/Thread",
            "currentThread",
            "()Ljava/lang/Thread;",
            &[],
        )?
        .l()?;
    let loader = env
        .call_method(
            thread,
            "getContextClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let package = env.new_string("org/broadinstitute/hellbender")?;
    let urls = env
        .call_method(
            loader,
            "getResources",
            "(Ljava/lang/String;)Ljava/util/Enumeration;",
            &[(&package).into()],
        )?
        .l()?;
    Ok(env.call_method(urls, "hasMoreElements", "()Z", &[])?.z()?)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn unknownCommandInEmptyPackage(
    env: &mut jni::JNIEnv,
    name: &str,
) -> crate::reference_types::HtsResult<()> {
    // Main.printUsage with no discovered program groups, followed by getSuggestedAlternateCommand.
    const BOLDRED: &str = "\x1b[1m\x1b[31m";
    const GREEN: &str = "\x1b[32m";
    const WHITE: &str = "\x1b[37m";
    const KNRM: &str = "\x1b[0m";
    let usage=format!("{BOLDRED}USAGE:  {GREEN}<program name>{BOLDRED} [-h]\n\n{KNRM}{BOLDRED}Available Programs:\n{KNRM}{WHITE}{}\n{KNRM}", "-".repeat(86));
    crate::command_line_program::printErrorLine(env, &usage)?;
    Err(crate::reference_types::Failure(
        2,
        format!("'{name}' is not a valid command.\n"),
    ))
}

/// Finish the top-level native executable after all command calls have returned.
/// Embedding callers retain the runtime across invocations.
///
/// # Safety
/// The calling executable must own process termination, with no live or future
/// attachments or callbacks to the shared read JVM.
#[doc(hidden)]
pub unsafe fn finish_cli(status: ExitCode) -> ExitCode {
    #[cfg(feature = "htsjdk-jni")]
    if let Err(error) = unsafe { crate::read_runtime::shutdown_cli_vm() } {
        eprintln!("{}", error.1);
        if status == ExitCode::SUCCESS {
            return ExitCode::from(error.0);
        }
    }
    status
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_snake_case)]
pub(crate) fn printStackTraceOnUserExceptions(
    env: &mut jni::JNIEnv,
) -> crate::reference_types::HtsResult<bool> {
    let key = env.new_string("GATK_STACKTRACE_ON_USER_EXCEPTION")?;
    let value = env
        .call_static_method(
            "java/lang/System",
            "getenv",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?;
    let true_string = env.new_string("true")?;
    if env
        .call_method(
            true_string,
            "equals",
            "(Ljava/lang/Object;)Z",
            &[(&value).into()],
        )?
        .z()?
    {
        return Ok(true);
    }
    Ok(env
        .call_static_method(
            "java/lang/Boolean",
            "getBoolean",
            "(Ljava/lang/String;)Z",
            &[(&key).into()],
        )?
        .z()?)
}

#[cfg(feature = "htsjdk-jni")]
mod picard {
    use crate::command_line_program::{platformArguments, printDecoratedUserException, printErrorLine};
    use crate::java_stack_trace::Site;
    use crate::picard_command_line_program_executor::PicardCommandLineProgramExecutor;
    use crate::reference_types::{Failure, HtsResult};
    use jni::objects::{JClass, JObject, JObjectArray};
    use jni::JNIEnv;
    use std::{ffi::OsString, process::ExitCode};

    const CLASSES: &str = include_str!("../../../bridge/picard-tools.list");
    const LOCK: &str = include_str!("../../../bridge/picard-release.sha256");

    pub(super) fn registered_names() -> impl Iterator<Item = &'static str> {
        CLASSES.lines().filter_map(|class| class.rsplit('/').next())
    }

    pub(super) fn registered_class(name: &str) -> Option<&'static str> {
        CLASSES.lines().find(|class| class.rsplit('/').next() == Some(name))
    }

    fn extract_command_line_program<'a>(env: &mut JNIEnv<'a>, class: &str)
        -> HtsResult<PicardCommandLineProgramExecutor<'a>> {
        // Barclay uses the context loader during its package scan. In particular this
        // preserves the lookup behavior when the launcher supplies a custom loader.
        let finder = env.new_object("org/broadinstitute/barclay/argparser/ClassFinder", "()V", &[])?;
        let base = env.find_class("picard/cmdline/CommandLineProgram")?;
        for package in ["org.broadinstitute.hellbender", "picard"] {
            let package = env.new_string(package)?;
            env.call_method(&finder, "find", "(Ljava/lang/String;Ljava/lang/Class;)V",
                &[(&package).into(), (&base).into()])?;
        }
        let classes = env.call_method(&finder, "getClasses", "()Ljava/util/Set;", &[])?.l()?;
        let iter = env.call_method(classes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let wanted = class.replace('/', ".");
        while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
            let found = env.with_local_frame_returning_local(12, |env| {
                let found = env.call_method(&iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
                let name = jni::objects::JString::from(
                    env.call_method(&found, "getName", "()Ljava/lang/String;", &[])?.l()?);
                let name: String = env.get_string(&name)?.into();
                Ok::<_, jni::errors::Error>(if name == wanted { found } else { JObject::null() })
            })?;
            if !found.is_null() {
                let c = JClass::from(found);
                return Ok(PicardCommandLineProgramExecutor::new(env.new_object(c, "()V", &[])?));
            }
        }
        Err(Failure(2, format!("'{}' is not a valid command.\n", class.rsplit('/').next().unwrap_or(class))))
    }

    fn arguments<'a>(env: &mut JNIEnv<'a>, args: &[String]) -> HtsResult<JObjectArray<'a>> {
        let values = env.new_object_array(i32::try_from(args.len()).map_err(|e| e.to_string())?,
            "java/lang/String", JObject::null())?;
        for (i, arg) in args.iter().enumerate() {
            let value = env.auto_local(env.new_string(arg)?);
            env.set_object_array_element(&values, i as i32, &value)?;
        }
        Ok(values)
    }

    fn instance_main(env: &mut JNIEnv, class: &str, args: &[OsString]) -> HtsResult<u8> {
        crate::utils::forceJVMLocaleToUSEnglish(env)?;
        let key = env.new_string("picard.useLegacyParser")?;
        let value = env.new_string("false")?;
        env.call_static_method("java/lang/System", "setProperty",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;", &[(&key).into(), (&value).into()])?;
        crate::logging_utils::initialize(env)?;
        let args = platformArguments(env, args)?;
        let _config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &args)?;
        if args.iter().any(|value| matches!(value.as_str(), "-version" | "--version")) {
            super::print_version_to_system_out(env)?;
            return Ok(0);
        }
        let program = extract_command_line_program(env, class)?;
        let args = arguments(env, &args)?;
        let result = program.instanceMain(env, &args).map_err(|error| {
            let main = "org.broadinstitute.hellbender.Main";
            let mut failure = Failure::from(error);
            for site in [
                Site::new("org.broadinstitute.hellbender.cmdline.PicardCommandLineProgramExecutor",
                    "instanceMain", "PicardCommandLineProgramExecutor.java", 37),
                Site::new(main, "runCommandLineProgram", "Main.java", 166),
                Site::new(main, "mainEntry", "Main.java", 209),
                Site::new(main, "main", "Main.java", 306),
            ] {
                failure = site.propagates(env, failure);
            }
            failure
        })?;
        let (value, status) = match result {
            Ok(value) => (value, 0),
            Err(error) => (error.getToolReturnCode(), 4),
        };
        let output = env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?.l()?;
        let message = env.new_string(format!("Tool returned:\n{value}"))?;
        env.call_method(output, "println", "(Ljava/lang/String;)V", &[(&message).into()])?;
        Ok(status)
    }

    // Match Main.handleStorageException, including Java's rendering of nullable fields.
    fn handle_storage_exception(env: &mut JNIEnv, exception: &JObject) -> HtsResult<()> {
        let err = env.get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?.l()?;
        let code = env.call_method(exception, "getCode", "()I", &[])?.i()?;
        printErrorLine(env, &format!("code:      {code}"))?;
        for (label, method) in [
            ("message:   ", "getMessage"),
            ("reason:    ", "getReason"),
            ("location:  ", "getLocation"),
        ] {
            let value = env.call_method(exception, method, "()Ljava/lang/String;", &[])?.l()?;
            let prefix = env.new_string(label)?;
            env.call_method(&err, "print", "(Ljava/lang/String;)V", &[(&prefix).into()])?;
            env.call_method(&err, "println", "(Ljava/lang/String;)V", &[(&value).into()])?;
        }
        let retryable = env.call_method(exception, "isRetryable", "()Z", &[])?.z()?;
        printErrorLine(env, &format!("retryable: {retryable}"))?;
        env.call_method(exception, "printStackTrace", "()V", &[])?;
        Ok(())
    }

    fn report_exception(env: &mut JNIEnv, failure: Failure) -> HtsResult<u8> {
        if env.exception_check()? {
            let exception = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&exception, "com/google/cloud/storage/StorageException")? {
                handle_storage_exception(env, &exception)?;
                return Ok(3);
            }
            let code = if env.is_instance_of(&exception, "java/lang/OutOfMemoryError")? {
                137
            } else if env.is_instance_of(&exception, "java/lang/Error")? {
                1
            } else {
                3
            };
            env.call_method(exception, "printStackTrace", "()V", &[])?;
            return Ok(code);
        }
        let message = if matches!(failure.0, 1 | 2) {
            printDecoratedUserException(&failure.1)
        } else { failure.1 };
        printErrorLine(env, &message)?;
        Ok(failure.0)
    }

    pub(super) fn run(class: &str, args: &[OsString]) -> ExitCode {
        let result = crate::reference_jvm::with_tool_dependencies(LOCK, false, |env| {
            instance_main(env, class, args).or_else(|error| report_exception(env, error))
                .map_err(|error| crate::reference_types::pending(env, error).1)
        });
        match result {
            Ok(code) => ExitCode::from(code),
            Err(message) => {
                eprintln!("{message}");
                ExitCode::from(3)
            }
        }
    }
}

#[cfg(feature = "jvm-free")]
#[allow(non_snake_case)]
mod usage {
    use crate::copy_number_program_group::CopyNumberProgramGroup;
    use crate::coverage_analysis_program_group::CoverageAnalysisProgramGroup;
    #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
    use crate::example_program_group::ExampleProgramGroup;
    use crate::flow_based_program_group::FlowBasedProgramGroup;
    use crate::methylation_program_group::MethylationProgramGroup;
    use crate::short_variant_discovery_program_group::ShortVariantDiscoveryProgramGroup;
    use crate::structural_variant_discovery_program_group::StructuralVariantDiscoveryProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::diagnostics_and_qc_program_group::DiagnosticsAndQCProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::intervals_manipulation_program_group::IntervalsManipulationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::other_program_group::OtherProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::read_data_manipulation_program_group::ReadDataManipulationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::reference_program_group::ReferenceProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_evaluation_program_group::VariantEvaluationProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_filtering_program_group::VariantFilteringProgramGroup;
    use rupicard_core::picard::cmdline::programgroups::variant_manipulation_program_group::VariantManipulationProgramGroup;
    use std::collections::BTreeMap;
    use std::fmt::Write;
    const KNRM: &str = "\x1b[0m";
    const RED: &str = "\x1b[31m";
    const GREEN: &str = "\x1b[32m";
    const CYAN: &str = "\x1b[36m";
    const WHITE: &str = "\x1b[37m";
    const BOLDRED: &str = "\x1b[1m\x1b[31m";
    const RULE: &str =
        "--------------------------------------------------------------------------------------";

    #[derive(Clone, Copy)]
    enum Stage {
        Stable,
        Beta,
        Experimental,
    }

    pub(super) struct CommandLineProgramProperties {
        pub(super) name: &'static str,
        group: &'static str,
        description: &'static str,
        stage: Stage,
        oneLineSummary: &'static str,
        #[cfg(feature = "native-picard")]
        picard: bool,
    }

    macro_rules! program {
        ($name:literal,$group:ident,$stage:ident,$summary:literal) => {
            CommandLineProgramProperties {
                name: $name,
                group: $group::getName(),
                description: $group::getDescription(),
                stage: Stage::$stage,
                oneLineSummary: $summary,
                #[cfg(feature = "native-picard")]
                picard: false,
            }
        };
    }

    // GATK 4.7.0.0 CommandLineProgramProperties for the native dispatch table.
    // Grouping and display order are applied only when rendering usage.
    #[rustfmt::skip]
    pub(super) const TOOLS: &[CommandLineProgramProperties] = &[
        program!("CountBases", CoverageAnalysisProgramGroup, Stable, "Count bases in a SAM/BAM/CRAM file"),
        program!("CountReads", CoverageAnalysisProgramGroup, Stable, "Count reads in a SAM/BAM/CRAM file"),
        program!("GenomicsDBImport", ShortVariantDiscoveryProgramGroup, Stable, "Import VCFs to GenomicsDB"),
        program!("GenotypeGVCFs", ShortVariantDiscoveryProgramGroup, Stable, "Perform joint genotyping on one or more samples pre-called with HaplotypeCaller"),
        program!("CountVariants", VariantEvaluationProgramGroup, Stable, "Counts variant records in a VCF file, regardless of filter status."),
        program!("MergeMutect2CallsWithMC3", VariantEvaluationProgramGroup, Experimental, "UNSUPPORTED.  FOR EVALUATION ONLY. Merge M2 calls with MC"),
        program!("Concordance", VariantEvaluationProgramGroup, Stable, "Evaluate concordance of an input VCF against a validated truth VCF"),
        program!("CountBasesInReference", ReferenceProgramGroup, Stable, "Count the numbers of each base in a reference file"),
        program!("CountFalsePositives", VariantEvaluationProgramGroup, Beta, "Count PASS variants"),
        program!("FastaReferenceMaker", ReferenceProgramGroup, Stable, "Create snippets of a fasta file"),
        program!("FastaAlternateReferenceMaker", ReferenceProgramGroup, Stable, "Create an alternative reference by combining a fasta with a vcf."),
        program!("GetSampleName", DiagnosticsAndQCProgramGroup, Stable, "Emit a single sample name"),
        program!("IndexFeatureFile", OtherProgramGroup, Stable, "Creates an index for a feature file, e.g. VCF or BED file."),
        program!("FlagStat", DiagnosticsAndQCProgramGroup, Stable, "Accumulate flag statistics given a BAM file"),
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        program!("DownsampleByDuplicateSet", ReadDataManipulationProgramGroup, Beta, "Discard a set fraction of duplicate sets from a UMI-grouped bam"),
        program!("PrintReadsHeader", ReadDataManipulationProgramGroup, Stable, "Print the header from a SAM/BAM/CRAM file"),
        program!("EvaluateInfoFieldConcordance", VariantEvaluationProgramGroup, Beta, "Evaluate concordance of info fields in an input VCF against a validated truth VCF"),
        program!("ReferenceBlockConcordance", VariantEvaluationProgramGroup, Stable, "Evaluate GVCF reference block concordance of an input GVCF against a truth GVCF"),
        program!("AnnotateIntervals", CopyNumberProgramGroup, Stable, "Annotates intervals with GC content, mappability, and segmental-duplication content"),
        program!("PreprocessIntervals", IntervalsManipulationProgramGroup, Stable, "Prepares bins for coverage collection"),
        program!("VCFComparator", VariantEvaluationProgramGroup, Experimental, "Compare two VCFs"),
        program!("VariantRecalibrator", VariantFilteringProgramGroup, Stable, "Build a recalibration model to score variant quality for filtering purposes"),
        program!("ApplyVQSR", VariantFilteringProgramGroup, Stable, " Apply a score cutoff to filter variants based on a recalibration table"),
        program!("ExtractVariantAnnotations", VariantFilteringProgramGroup, Beta, "Extracts site-level variant annotations, labels, and other metadata from a VCF file to HDF5 files"),
        program!("TrainVariantAnnotationsModel", VariantFilteringProgramGroup, Beta, "Trains a model for scoring variant calls based on site-level annotations"),
        program!("NVScoreVariants", VariantFilteringProgramGroup, Beta, "Annotate a VCF with scores from a PyTorch-based Convolutional Neural Network (CNN)"),
        program!("ScoreVariantAnnotations", VariantFilteringProgramGroup, Beta, "Scores variant calls in a VCF file based on site-level annotations using a previously trained model"),
        program!("ValidateBasicSomaticShortMutations", VariantEvaluationProgramGroup, Experimental, "Check variants against tumor-normal bams representing the same samples, though not the ones from the actual calls."),
        program!("AnnotateVcfWithBamDepth", VariantEvaluationProgramGroup, Stable, "(Internal) Annotate a vcf with a bam's read depth at each variant locus"),
        program!("FilterIntervals", CopyNumberProgramGroup, Stable, "Filters intervals based on annotations and/or count statistics"),
        program!("CalculateMixingFractions", VariantEvaluationProgramGroup, Stable, "(Internal) Calculate proportions of different samples in a pooled bam"),
        program!("PrintBGZFBlockInformation", OtherProgramGroup, Experimental, "Print information about the compressed blocks in a BGZF format file"),
        program!("CollectReadCounts", CoverageAnalysisProgramGroup, Stable, "Collects read counts at specified intervals"),
        program!("CRAMIssue8768Detector", OtherProgramGroup, Experimental, "Analyze a CRAM file to check for base corruption caused by GATK issue 8768"),
        program!("CompareBaseQualities", DiagnosticsAndQCProgramGroup, Stable, "Compares the base qualities of two SAM/BAM/CRAM files"),
        program!("SplitCRAM", FlowBasedProgramGroup, Experimental, "Split CRAM files to smaller files efficiently"),
        program!("DumpTabixIndex", DiagnosticsAndQCProgramGroup, Stable, "Dumps a tabix index file."),
        program!("GetPileupSummaries", CoverageAnalysisProgramGroup, Stable, "Tabulates pileup metrics for inferring contamination"),
        program!("GatherPileupSummaries", DiagnosticsAndQCProgramGroup, Stable, "Combine output files from GetPileupSummary in the order defined by a sequence dictionary"),
        program!("CalculateContamination", DiagnosticsAndQCProgramGroup, Stable, "Calculate the fraction of reads coming from cross-sample contamination"),
        program!("GetNormalArtifactData", CoverageAnalysisProgramGroup, Stable, "Collects data for training normal artifact filter"),
        program!("GatherNormalArtifactData", CoverageAnalysisProgramGroup, Stable, "Combine output files from GetNormalArtifactData in the order defined by a sequence dictionary"),
        program!("MergeMutectStats", ShortVariantDiscoveryProgramGroup, Stable, "Merge the stats output by scatters of a single Mutect2 job"),
        program!("ShiftFasta", ReferenceProgramGroup, Beta, "Creates a shifted fasta file and shift_back file"),
        program!("GatherTranches", OtherProgramGroup, Beta, "Gathers scattered VQSLOD tranches into a single file"),
        #[cfg(all(feature = "jvm-free", feature = "bwa-index", feature = "gkl-bgzf", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
        program!("FilterAlignmentArtifacts", VariantFilteringProgramGroup, Experimental, "Filter alignment artifacts from a vcf callset."),
        program!("FilterVariantTranches", VariantFilteringProgramGroup, Stable, "Apply tranche filtering"),
        program!("RemoveNearbyIndels", VariantManipulationProgramGroup, Stable, "(Internal) Remove indels from the VCF file that are close to each other."),
        program!("UpdateVCFSequenceDictionary", VariantManipulationProgramGroup, Stable, "Updates the sequence dictionary in a variant file."),
        program!("AnnotateVcfWithExpectedAlleleFraction", VariantEvaluationProgramGroup, Stable, "(Internal) Annotate a vcf with expected allele fractions in pooled sequencing"),
        program!("MTLowHeteroplasmyFilterTool", VariantFilteringProgramGroup, Stable, "If too many low het sites, filter all low het sites"),
        program!("NuMTFilterTool", VariantFilteringProgramGroup, Stable, "Uses the median autosomal coverage and the allele depth to determine whether the allele might be a NuMT"),
        program!("CreateSomaticPanelOfNormals", VariantFilteringProgramGroup, Beta, "Make a panel of normals for use with Mutect2"),
        program!("CalculateAverageCombinedAnnotations", FlowBasedProgramGroup, Experimental, "Divides annotations that were summed by genomicsDB by number of samples to calculate average."),
        program!("ValidateVariants", VariantEvaluationProgramGroup, Stable, "Validate VCF"),
        program!("LeftAlignAndTrimVariants", VariantManipulationProgramGroup, Stable, "Left align and trim vairants"),
        program!("VariantsToTable", VariantEvaluationProgramGroup, Stable, "Extract fields from a VCF file to a tab-delimited table"),
        program!("CompareIntervalLists", IntervalsManipulationProgramGroup, Stable, "Compare two interval lists for equality"),
        program!("SplitIntervals", IntervalsManipulationProgramGroup, Stable, "Split intervals into sub-interval files."),
        program!("LearnReadOrientationModel", ShortVariantDiscoveryProgramGroup, Stable, "Get the maximum likelihood estimates of artifact prior probabilities in the orientation bias mixture model filter"),
        program!("CollectF1R2Counts", CoverageAnalysisProgramGroup, Stable, "Collect F1R2 read counts for the Mutect2 orientation bias mixture model filter"),
        program!("VariantFiltration", VariantFilteringProgramGroup, Stable, "Filter variant calls based on INFO and/or FORMAT annotations"),
        program!("PrintFileDiagnostics", OtherProgramGroup, Experimental, "Print diagnostic information about a genomics file to stdout"),
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        program!("HtsgetReader", ExampleProgramGroup, Experimental, "Download a file using htsget"),
        program!("GatherVcfsCloud", VariantManipulationProgramGroup, Stable, "Gathers multiple VCF files from a scatter operation into a single VCF file"),
        program!("TransferReadTags", ReadDataManipulationProgramGroup, Experimental, "Incorporate read tags in a SAM file to that of a matching SAM file"),
        program!("PostProcessReadsForRSEM", ReadDataManipulationProgramGroup, Beta, "Reorder reads before running RSEM"),
        program!("PrintDistantMates", ReadDataManipulationProgramGroup, Stable, "Unmaps reads with distant mates."),
        program!("CallCopyRatioSegments", CopyNumberProgramGroup, Stable, "Calls copy-ratio segments as amplified, deleted, or copy-number neutral"),
        program!("ConvertCountsToDepthFile", StructuralVariantDiscoveryProgramGroup, Experimental, "Converts *.counts.tsv to .rd.txt"),
        program!("CondenseDepthEvidence", StructuralVariantDiscoveryProgramGroup, Experimental, "Merges adjacent DepthEvidence records."),
        program!("PrintReadCounts", StructuralVariantDiscoveryProgramGroup, Experimental, "Prints count files for CNV determination."),
        program!("PrintSVEvidence", StructuralVariantDiscoveryProgramGroup, Experimental, "Merges SV evidence records."),
        program!("GeneExpressionEvaluation", CoverageAnalysisProgramGroup, Beta, "Evaluate gene expression from RNA-seq reads aligned to genome."),
        program!("SiteDepthtoBAF", StructuralVariantDiscoveryProgramGroup, Experimental, "Convert SiteDepth to BafEvidence"),
        program!("CollectSVEvidence", StructuralVariantDiscoveryProgramGroup, Beta, "Gathers paired-end and split read evidence files for use in the GATK-SV pipeline."),
        program!("ModelSegments", CopyNumberProgramGroup, Stable, "Models segmented copy ratios from denoised copy ratios and segmented minor-allele fractions from allelic counts"),
        program!("CombineSegmentBreakpoints", CopyNumberProgramGroup, Experimental, "Combine the breakpoints of two segment files and annotate the resulting intervals with chosen columns from each file."),
        program!("TagGermlineEvents", CopyNumberProgramGroup, Experimental, "Do a simplistic tagging of germline events in a tumor segment file."),
        program!("ConvertHeaderlessHadoopBamShardToBam", ReadDataManipulationProgramGroup, Beta, "Convert a headerless BAM shard into a readable BAM"),
        program!("CreateHadoopBamSplittingIndex", OtherProgramGroup, Beta, "Create a Hadoop BAM splitting index"),
        program!("DenoiseReadCounts", CopyNumberProgramGroup, Stable, "Denoises read counts to produce denoised copy ratios"),
        program!("DetermineGermlineContigPloidy", CopyNumberProgramGroup, Stable, "Determines the baseline contig ploidy for germline samples given counts data"),
        program!("GermlineCNVCaller", CopyNumberProgramGroup, Stable, "Calls copy-number variants in germline samples given their counts and the output of DetermineGermlineContigPloidy"),
        program!("PostprocessGermlineCNVCalls", CopyNumberProgramGroup, Stable, "Postprocesses the output of GermlineCNVCaller and generates VCFs and denoised copy ratios"),
        program!("PlotDenoisedCopyRatios", CopyNumberProgramGroup, Stable, "Creates plots of denoised copy ratios"),
        program!("PlotModeledSegments", CopyNumberProgramGroup, Stable, "Creates plots of denoised and segmented copy-ratio and minor-allele-fraction estimates"),
        program!("CreateReadCountPanelOfNormals", CopyNumberProgramGroup, Stable, "Creates a panel of normals for read-count denoising"),
        program!("HaplotypeBasedVariantRecaller", ShortVariantDiscoveryProgramGroup, Experimental, "Calculate likelihood matrix for each Allele in VCF against a set of Reads limited by a set of Haplotypes"),
        program!("SplitNCigarReads", ReadDataManipulationProgramGroup, Stable, "Split Reads with N in Cigar"),
        program!("ASEReadCounter", CoverageAnalysisProgramGroup, Stable, "Generates table of filtered base counts at het sites for allele specific expression"),
        program!("MethylationTypeCaller", MethylationProgramGroup, Experimental, "Identify methylated bases from bisulfite sequenced, methylation-aware BAMs"),
        program!("DepthOfCoverage", CoverageAnalysisProgramGroup, Beta, "Generate coverage summary information for reads data"),
        program!("CallableLoci", CoverageAnalysisProgramGroup, Experimental, "Determine callable status of loci"),
        program!("Pileup", CoverageAnalysisProgramGroup, Stable, "Prints read alignments in samtools pileup format"),
        program!("CheckPileup", DiagnosticsAndQCProgramGroup, Stable, "Compare GATK's internal pileup to a reference Samtools mpileup"),
        program!("ClipReads", ReadDataManipulationProgramGroup, Stable, "Clip reads in a SAM/BAM/CRAM file"),
        program!("PrintReads", ReadDataManipulationProgramGroup, Stable, "Print reads in the SAM/BAM/CRAM file"),
        program!("UnmarkDuplicates", ReadDataManipulationProgramGroup, Stable, "Clears the 0x400 duplicate SAM flag"),
        program!("AddOriginalAlignmentTags", ReadDataManipulationProgramGroup, Experimental, "Adds Original Alignment tag and original mate contig tag"),
        program!("FixMisencodedBaseQualityReads", ReadDataManipulationProgramGroup, Stable, "Fix Illumina base quality scores in a SAM/BAM/CRAM file"),
        program!("RevertBaseQualityScores", ReadDataManipulationProgramGroup, Stable, "Revert Quality Scores in a SAM/BAM/CRAM file"),
        program!("ApplyBQSR", ReadDataManipulationProgramGroup, Stable, "Apply base quality score recalibration"),
        program!("AnalyzeCovariates", DiagnosticsAndQCProgramGroup, Stable, "Evaluate and compare base quality score recalibration (BQSR) tables"),
        #[cfg(feature = "gkl-bgzf")]
        program!("ComposeSTRTableFile", ReferenceProgramGroup, Stable, "Composes a genome-wide STR location table used for DragSTR model auto-calibration"),
        #[cfg(feature = "gkl-bgzf")]
        program!("CalibrateDragstrModel", ShortVariantDiscoveryProgramGroup, Stable, "estimates the parameters for the DRAGstr model"),
        #[cfg(feature = "gkl-bgzf")]
        program!("VariantEval", VariantEvaluationProgramGroup, Beta, "General-purpose tool for variant evaluation (% in dbSNP, genotype concordance, Ti/Tv ratios, and a lot more)"),
        #[cfg(feature = "gkl-bgzf")]
        program!("AlleleFrequencyQC", VariantEvaluationProgramGroup, Beta, "General-purpose tool for variant evaluation (% in dbSNP, genotype concordance, Ti/Tv ratios, and a lot more)"),
        #[cfg(feature = "gkl-bgzf")]
        program!("CalculateGenotypePosteriors", VariantEvaluationProgramGroup, Stable, "Calculate genotype posterior probabilities given family and/or known population genotypes"),
        #[cfg(feature = "gkl-bgzf")]
        program!("SelectVariants", VariantManipulationProgramGroup, Stable, "Select a subset of variants from a VCF file"),
        #[cfg(feature = "gkl-bgzf")]
        program!("VariantAnnotator", VariantManipulationProgramGroup, Stable, "Tool for adding annotations to VCF files"),
        #[cfg(feature = "gkl-bgzf")]
        program!("SVAnnotate", StructuralVariantDiscoveryProgramGroup, Stable, "Adds gene overlap and variant consequence annotations to SV VCF from GATK-SV pipeline"),
        #[cfg(feature = "gkl-bgzf")]
        program!("SVConcordance", StructuralVariantDiscoveryProgramGroup, Beta, "Annotates structural variant genotype concordance"),
        #[cfg(feature = "gkl-bgzf")]
        program!("GroupedSVCluster", StructuralVariantDiscoveryProgramGroup, Beta, "Clusters structural variants grouping by type, size, and track overlap"),
        #[cfg(feature = "gkl-bgzf")]
        program!("SVCluster", StructuralVariantDiscoveryProgramGroup, Beta, "Clusters structural variants"),
        #[cfg(feature = "gkl-bgzf")]
        program!("JointGermlineCNVSegmentation", StructuralVariantDiscoveryProgramGroup, Beta, "Combine segmented gCNV VCFs."),
        #[cfg(feature = "gkl-bgzf")]
        program!("FilterFuncotations", VariantEvaluationProgramGroup, Experimental, "Filter variants based on clinically-significant Funcotations."),
        #[cfg(feature = "gkl-bgzf")]
        program!("FuncotateSegments", VariantEvaluationProgramGroup, Beta, "Functional annotation for segment files.  The output formats are not well-defined and subject to change."),
        #[cfg(feature = "gkl-bgzf")]
        program!("Funcotator", VariantEvaluationProgramGroup, Stable, "Functional Annotator"),
        #[cfg(feature = "gkl-bgzf")]
        program!("SVStratify", StructuralVariantDiscoveryProgramGroup, Beta, "Annotates variants by SV type, size, and reference tracks"),
        #[cfg(feature = "gkl-bgzf")]
        program!("CombineGVCFs", ShortVariantDiscoveryProgramGroup, Stable, "Merges one or more HaplotypeCaller GVCF files into a single GVCF with appropriate annotations"),
        #[cfg(feature = "gkl-bgzf")]
        program!("GnarlyGenotyper", ShortVariantDiscoveryProgramGroup, Beta, "Perform \"quick and dirty\" joint genotyping on one or more samples pre-called with HaplotypeCaller"),
        program!("BaseRecalibrator", ReadDataManipulationProgramGroup, Stable, "Generates recalibration table for Base Quality Score Recalibration (BQSR)"),
        program!("GatherBQSRReports", OtherProgramGroup, Stable, "Gathers scattered BQSR recalibration reports into a single file"),
        program!("SplitReads", ReadDataManipulationProgramGroup, Stable, "Outputs reads from a SAM/BAM/CRAM by read group, sample and library name"),
        program!("LeftAlignIndels", ReadDataManipulationProgramGroup, Stable, "Left-aligns indels from reads in a SAM/BAM/CRAM file"),
        #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
        program!("BwaSpark", ReadDataManipulationProgramGroup, Beta, "Align reads to a given reference using BWA on Spark"),
        #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
        program!("BwaAndMarkDuplicatesPipelineSpark", ReadDataManipulationProgramGroup, Beta, "Takes name-sorted file and runs BWA and MarkDuplicates."),
        #[cfg(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
        program!("BwaMemIndexImageCreator", ReferenceProgramGroup, Stable, "Create a BWA-MEM index image file for use with GATK BWA tools"),
        program!("GtfToBed", ShortVariantDiscoveryProgramGroup, Stable, "Gencode GTF to BED"),
        program!("CompareReferences", ReferenceProgramGroup, Experimental, "Display reference comparison as a tab-delimited table and summarize reference differences."),
        program!("CheckReferenceCompatibility", ReferenceProgramGroup, Experimental, "Check a BAM/VCF for compatibility against specified references."),
        #[cfg(all(feature = "preview-file-tools", not(feature = "htsjdk-jni")))]
        program!("ExampleMultiFeatureWalker", ExampleProgramGroup, Stable, "Example of a MultiFeatureWalker subclass."),
        program!("GroundTruthScorer", FlowBasedProgramGroup, Experimental, "Score reads against a reference/ground truth"),
        program!("GroundTruthReadsBuilder", FlowBasedProgramGroup, Experimental, "Produces a flexible and robust ground truth set for base calling training"),
        program!("FlowFeatureMapper", FlowBasedProgramGroup, Experimental, "Map/find features in BAM file, output VCF. Initially mapping SNVs"),
        program!("FlowPairHMMAlignReadsToHaplotypes", FlowBasedProgramGroup, Experimental, "Produces readxhaplotype matrix with likelihoods of read / haplotype"),
        program!("AddFlowBaseQuality", FlowBasedProgramGroup, Experimental, "Add base quality attribute to reads in in the SAM/BAM/CRAM file"),
        program!("AddFlowSNVQuality", FlowBasedProgramGroup, Experimental, "Add SNV Quality to the flow-based CRAM"),
        program!("ReadAnonymizer", OtherProgramGroup, Experimental, "Replace bases in reads with reference bases."),
        program!("CollectAllelicCounts", CoverageAnalysisProgramGroup, Stable, "Collects reference and alternate allele counts at specified sites"),
        #[cfg(feature = "preview-cloud-tools")]
        program!("ParallelCopyGCSDirectoryIntoHDFSSpark", OtherProgramGroup, Beta, "Parallel copy a file or directory from Google Cloud Storage into the HDFS file system used by Spark"),
        #[cfg(feature = "preview-cloud-tools")]
        program!("FuncotatorDataSourceDownloader", VariantEvaluationProgramGroup, Stable, "Data source downloader for Funcotator."),
        program!("CollectAllelicCountsSpark", CoverageAnalysisProgramGroup, Stable, "Collects reference and alternate allele counts at specified sites"),
        program!("PrintVariantsSpark", VariantManipulationProgramGroup, Stable, "Prints out variants from the input VCF."),
        program!("PrintReadsSpark", ReadDataManipulationProgramGroup, Stable, "PrintReads on Spark"),
        program!("SortSamSpark", ReadDataManipulationProgramGroup, Beta, "SortSam on Spark (works on SAM/BAM/CRAM)"),
        program!("RevertSamSpark", ReadDataManipulationProgramGroup, Beta, "Reverts SAM, BAM or CRAM files to a previous state."),
        program!("MarkDuplicatesSpark", ReadDataManipulationProgramGroup, Stable, "MarkDuplicates on Spark"),
        program!("CompareDuplicatesSpark", DiagnosticsAndQCProgramGroup, Beta, "Determine if two potentially identical BAMs have the same duplicate reads"),
        program!("PileupSpark", CoverageAnalysisProgramGroup, Beta, "Prints read alignments in samtools pileup format"),
        program!("ExtractOriginalAlignmentRecordsByNameSpark", ReadDataManipulationProgramGroup, Beta, "Subsets reads by name"),
        program!("CalcMetadataSpark", DiagnosticsAndQCProgramGroup, Beta, "(Internal) Collects read metrics relevant to structural variant discovery"),
        program!("ExtractSVEvidenceSpark", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Extracts evidence of structural variations from reads"),
        program!("ApplyBQSRSpark", ReadDataManipulationProgramGroup, Beta, "Apply base quality score recalibration on Spark"),
        program!("BaseRecalibratorSpark", ReadDataManipulationProgramGroup, Beta, "Generate recalibration table for Base Quality Score Recalibration (BQSR) on Spark"),
        program!("BQSRPipelineSpark", ReadDataManipulationProgramGroup, Beta, "Both steps of BQSR (BaseRecalibrator and ApplyBQSR) on Spark"),
        program!("CountReadsSpark", CoverageAnalysisProgramGroup, Stable, "Counts reads in the input SAM/BAM"),
        program!("CountBasesSpark", CoverageAnalysisProgramGroup, Stable, "Counts bases in the input SAM/BAM"),
        program!("CountVariantsSpark", VariantEvaluationProgramGroup, Stable, "CountVariants on Spark"),
        program!("FlagStatSpark", DiagnosticsAndQCProgramGroup, Stable, "Spark tool to accumulate flag statistics"),
        program!("CollectQualityYieldMetricsSpark", DiagnosticsAndQCProgramGroup, Beta, "Collects quality yield metrics from SAM/BAM/CRAM file(s)."),
        program!("CollectInsertSizeMetricsSpark", DiagnosticsAndQCProgramGroup, Beta, "Collects insert size distribution information on alignment data"),
        program!("CollectMultipleMetricsSpark", DiagnosticsAndQCProgramGroup, Beta, "Runs multiple metrics collection modules for a given alignment file"),
        program!("MeanQualityByCycleSpark", DiagnosticsAndQCProgramGroup, Beta, "MeanQualityByCycle on Spark"),
        program!("QualityScoreDistributionSpark", DiagnosticsAndQCProgramGroup, Beta, "QualityScoreDistribution on Spark"),
        program!("CollectBaseDistributionByCycleSpark", DiagnosticsAndQCProgramGroup, Beta, "Collects base distribution per cycle in SAM/BAM/CRAM file(s)."),
        program!("MergeAnnotatedRegions", CopyNumberProgramGroup, Experimental, "Merge annotated genomic regions based entirely on touching/overlapping intervals."),
        program!("MergeAnnotatedRegionsByAnnotation", CopyNumberProgramGroup, Experimental, "Merge annotated genomic regions within specified distance if annotation value(s) are exactly the same."),
    ];

    #[cfg(feature = "native-picard")]
    pub(super) fn picardTool(name: &str) -> Option<&'static str> {
        use rupicard::{registry::TOOLS as PICARD, tool::{find, Route}};
        find(PICARD, name).filter(|t| t.route == Route::Native).map(|t| t.name)
    }

    #[cfg(feature = "native-picard")]
    fn picardTools() -> impl Iterator<Item = CommandLineProgramProperties> {
        use rupicard_core::helpers::h_discover::{Feature, PROGRAMS};
        PROGRAMS.iter().filter_map(|program| {
            let p = program.properties?;
            if p.omit || picardTool(program.name).is_none() {
                return None;
            }
            Some(CommandLineProgramProperties {
                name: program.name,
                group: p.group,
                description: p.description,
                stage: match p.feature {
                    Feature::Experimental => Stage::Experimental,
                    Feature::Beta => Stage::Beta,
                    Feature::Stable => Stage::Stable,
                },
                oneLineSummary: p.summary,
                picard: true,
            })
        })
    }

    pub(super) fn toolNames() -> String {
        let names = TOOLS.iter().map(|tool| tool.name);
        #[cfg(feature = "native-picard")]
        let names = names.chain(picardTools().map(|tool| tool.name));
        names.collect::<Vec<_>>().join("\n")
    }

    fn getDisplaySummaryForTool(out: &mut String, tool: &CommandLineProgramProperties) {
        let name = tool.name;
        #[cfg(feature = "native-picard")]
        let annotated;
        #[cfg(feature = "native-picard")]
        let name = if tool.picard {
            annotated = format!("{name} (Picard)");
            &annotated
        } else {
            name
        };
        if tool.name.len() >= 45 {
            write!(out, "{GREEN}    {name}    ").unwrap();
        } else {
            write!(out, "{GREEN}    {name:<45}").unwrap();
        }
        match tool.stage {
            Stage::Experimental => write!(out, "{RED}(EXPERIMENTAL Tool) ").unwrap(),
            Stage::Beta => write!(out, "{RED}(BETA Tool) ").unwrap(),
            Stage::Stable => {}
        }
        writeln!(out, "{CYAN}{}{KNRM}", tool.oneLineSummary).unwrap();
    }

    pub(super) fn printUsage(mut destination: impl std::io::Write) {
        let mut out=format!("{BOLDRED}USAGE:  {GREEN}<program name>{BOLDRED} [-h]\n\n{KNRM}{BOLDRED}Available Programs:\n{KNRM}");
        let mut programsByGroup = BTreeMap::new();
        let programs = TOOLS.iter();
        #[cfg(feature = "native-picard")]
        let picard: Vec<_> = picardTools().collect();
        #[cfg(feature = "native-picard")]
        let programs = programs.chain(&picard);
        for tool in programs {
            programsByGroup
                .entry(tool.group)
                .or_insert_with(Vec::new)
                .push(tool);
        }
        for (group, mut tools) in programsByGroup {
            let heading = format!("{group}:");
            write!(out, "{WHITE}{RULE}\n{KNRM}").unwrap();
            writeln!(out, "{RED}{heading:<48} {:<45}{KNRM}", tools[0].description).unwrap();
            tools.sort_unstable_by_key(|tool| tool.name);
            for tool in tools {
                getDisplaySummaryForTool(&mut out, tool);
            }
            out.push('\n');
        }
        let _ = writeln!(destination, "{out}{WHITE}{RULE}\n{KNRM}");
    }
}
