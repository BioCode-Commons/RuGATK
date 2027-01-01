//! Native tool dispatch, corresponding to Main.java in GATK 4.7.0.0.
use std::{env, process::ExitCode};

use crate::count_variants;

#[allow(non_snake_case)]
fn printDecoratedExceptionMessage(out: &mut impl std::io::Write, message: &str, prefix: &str) {
    const RULE: &str = "***********************************************************************";
    let _ = writeln!(out, "{RULE}\n\n{prefix}{message}\n\n{RULE}");
}

// Main checks the uppercase environment key independently of the properties file.
#[allow(non_snake_case)]
fn printStackTraceOnUserExceptions() -> bool {
    env::var_os("GATK_STACKTRACE_ON_USER_EXCEPTION").as_deref()
        == Some(std::ffi::OsStr::new("true"))
}

#[allow(non_snake_case)]
pub(crate) fn handleUserException(message: &str) {
    use std::io::Write;
    let mut err = std::io::stderr().lock();
    printDecoratedExceptionMessage(&mut err, message, "A USER ERROR has occurred: ");
    // Keep the upstream hint for pipelines that compare error messages.
    if !printStackTraceOnUserExceptions() {
        let _ = writeln!(err, "Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
    }
}

/// Version fields from the checksum-locked GATK 4.7.0.0 release manifest.
const VERSION_LINES: [&str; 3] = [
    "The Genome Analysis Toolkit (GATK) v4.7.0.0",
    "HTSJDK Version: 5.0.0",
    "Picard Version: 3.5.0",
];

#[allow(non_snake_case)]
pub(crate) fn printVersionInfo() {
    for line in VERSION_LINES {
        println!("{line}");
    }
}

/// Pinned per-tool usage text, with hidden arguments added on request.
#[derive(Clone, Copy)]
pub(crate) enum ToolUsage {
    LocalAssembler,
    Embedded(&'static str, &'static str),
    GermlineCNV(&'static str),
    CheckReferenceCompatibility,
    CompareReferences,
    FlowPairHMMAlignReadsToHaplotypes,
    GroundTruthReadsBuilder,
    MergeMutect2CallsWithMC3,
    #[cfg(feature = "preview-file-tools")]
    ExampleIntervalWalker,
    #[cfg(feature = "preview-file-tools")]
    ExampleVariantWalker,
    #[cfg(feature = "preview-file-tools")]
    ExampleTwoPassVariantWalker,
    #[cfg(feature = "preview-file-tools")]
    ExampleReadWalkerWithVariants,
    #[cfg(feature = "preview-file-tools")]
    ExampleFeatureWalker,
    #[cfg(feature = "preview-file-tools")]
    ExampleMultiFeatureWalker,
    CompareIntervalLists,
    PathSeqBuildReferenceTaxonomy,
    CountBasesInReference,
    PathSeqBuildKmers,
    FindBadGenomicKmersSpark,
    PathSeqScoreSpark,
    FilterMutectCalls,
    FastaReferenceMaker,
    CountVariants,
    SplitIntervals,
    VariantsToTable,
    ExampleReadWalkerWithReference,
    ExamplePostTraversalPythonExecutor,
    ExampleStreamingPythonExecutor,
    ExamplePartialReadWalker,
    CountReads,
    CountBases,
    FlagStat,
    CountReadsSpark,
    CountBasesSpark,
    FlagStatSpark,
    GetSampleName,
    IndexFeatureFile,
    #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
    FilterAlignmentArtifacts,
    #[cfg(feature = "preview-file-tools")]
    HtsgetReader,
    #[cfg(feature = "preview-file-tools")]
    DownsampleByDuplicateSet,
    PrintReadsHeader,
    PrintReads,
    SplitReads,
    #[cfg(feature = "preview-cloud-tools")]
    ParallelCopyGCSDirectoryIntoHDFSSpark,
    #[cfg(feature = "preview-cloud-tools")]
    FuncotatorDataSourceDownloader,
    PrintBGZFBlockInformation,
    DumpTabixIndex,
    PrintFileDiagnostics,
    CRAMIssue8768Detector,
    SplitCRAM,
    CreateHadoopBamSplittingIndex,
    GatherVcfsCloud,
    ConvertHeaderlessHadoopBamShardToBam,
    #[cfg(feature = "gkl-bgzf")]
    VariantAnnotator,
    VCFComparator,
    GenomicsDBImport,
    GenotypeGVCFs,
    #[cfg(feature = "gkl-bgzf")]
    CombineGVCFs,
    #[cfg(feature = "gkl-bgzf")]
    ReblockGVCF,
}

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

    pub(crate) fn from_pages(name: &str) -> Option<Self> {
        Some(Self::Embedded(page(name, false)?, page(name, true)?))
    }

    pub(crate) fn text(self) -> &'static str {
        match self {
            Self::Embedded(standard, _) => standard,
            Self::GermlineCNV(text) => text,
            Self::LocalAssembler => page("LocalAssembler", false).expect("embedded usage"),
            Self::GroundTruthReadsBuilder => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/groundtruth/GroundTruthReadsBuilder.usage.txt"
            )),
            Self::CheckReferenceCompatibility => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/reference/CheckReferenceCompatibility.usage.txt"
            )),
            Self::CompareReferences => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/reference/CompareReferences.usage.txt"
            )),
            Self::FlowPairHMMAlignReadsToHaplotypes => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/featuremapping/FlowPairHMMAlignReadsToHaplotypes.usage.txt"
            )),
            Self::MergeMutect2CallsWithMC3 => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/validation/MergeMutect2CallsWithMC3.usage.txt"
            )),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleIntervalWalker => page("ExampleIntervalWalker", false).expect("embedded usage"),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleVariantWalker => page("ExampleVariantWalker", false).expect("embedded usage"),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleTwoPassVariantWalker => page("ExampleTwoPassVariantWalker", false).expect("embedded usage"),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleReadWalkerWithVariants => page("ExampleReadWalkerWithVariants", false).expect("embedded usage"),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleFeatureWalker => page("ExampleFeatureWalker", false).expect("embedded usage"),
            #[cfg(feature = "preview-file-tools")]
            Self::ExampleMultiFeatureWalker => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/examples/ExampleMultiFeatureWalker.usage.txt"
            )),
            Self::CompareIntervalLists => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/CompareIntervalLists.usage.txt"
            )),
            Self::FindBadGenomicKmersSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/sv/evidence/FindBadGenomicKmersSpark.usage.txt"
            )),
            Self::PathSeqBuildKmers => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pathseq/PathSeqBuildKmers.usage.txt"
            )),
            Self::PathSeqScoreSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pathseq/PathSeqScoreSpark.usage.txt"
            )),
            Self::PathSeqBuildReferenceTaxonomy => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pathseq/PathSeqBuildReferenceTaxonomy.usage.txt"
            )),
            Self::CountBasesInReference => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/fasta/CountBasesInReference.usage.txt"
            )),
            Self::FastaReferenceMaker => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/fasta/FastaReferenceMaker.usage.txt"
            )),
            Self::CountVariants => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/CountVariants.usage.txt"
            )),
            Self::SplitIntervals => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/SplitIntervals.usage.txt"
            )),
            Self::VariantsToTable => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable.usage.txt"
            )),
            Self::ExampleReadWalkerWithReference => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/examples/ExampleReadWalkerWithReference.usage.txt"
            )),
            Self::ExamplePostTraversalPythonExecutor => page("ExamplePostTraversalPythonExecutor", false).expect("embedded usage"),
            Self::ExampleStreamingPythonExecutor => page("ExampleStreamingPythonExecutor", false).expect("embedded usage"),
            Self::ExamplePartialReadWalker => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/examples/ExamplePartialReadWalker.usage.txt"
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
            Self::CountReadsSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/CountReadsSpark.usage.txt"
            )),
            Self::CountBasesSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/CountBasesSpark.usage.txt"
            )),
            Self::FlagStatSpark => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/pipelines/FlagStatSpark.usage.txt"
            )),
            Self::GetSampleName => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/GetSampleName.usage.txt"
            )),
            Self::IndexFeatureFile => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/IndexFeatureFile.usage.txt"
            )),
            #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
            Self::FilterAlignmentArtifacts => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/realignmentfilter/FilterAlignmentArtifacts.usage.txt"
            )),
            #[cfg(feature = "preview-file-tools")]
            Self::HtsgetReader => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/HtsgetReader.usage.txt"
            )),
            #[cfg(feature = "preview-file-tools")]
            Self::DownsampleByDuplicateSet => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/consensus/DownsampleByDuplicateSet.usage.txt"
            )),
            Self::PrintReadsHeader => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/PrintReadsHeader.usage.txt"
            )),
            Self::PrintReads => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/PrintReads.usage.txt"
            )),
            Self::SplitReads => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/SplitReads.usage.txt"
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
            Self::DumpTabixIndex => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/DumpTabixIndex.usage.txt"
            )),
            Self::PrintFileDiagnostics => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/PrintFileDiagnostics.usage.txt"
            )),
            Self::CRAMIssue8768Detector => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/CRAMIssue8768Detector.usage.txt"
            )),
            Self::SplitCRAM => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/SplitCRAM.usage.txt"
            )),
            Self::CreateHadoopBamSplittingIndex => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/spark/CreateHadoopBamSplittingIndex.usage.txt"
            )),
            Self::GatherVcfsCloud => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/GatherVcfsCloud.usage.txt"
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
            Self::VCFComparator => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/VCFComparator.usage.txt"
            )),
            Self::GenomicsDBImport => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/genomicsdb/GenomicsDBImport.usage.txt"
            )),
            Self::FilterMutectCalls => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/mutect/filtering/FilterMutectCalls.usage.txt"
            )),
            Self::GenotypeGVCFs => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs.usage.txt"
            )),
            #[cfg(feature = "gkl-bgzf")]
            Self::CombineGVCFs => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/CombineGVCFs.usage.txt"
            )),
            #[cfg(feature = "gkl-bgzf")]
            Self::ReblockGVCF => include_str!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/ReblockGVCF.usage.txt"
            )),
        }
    }

    /// The release pages contain the defaults at tool construction. A
    /// configured reader has already converted these properties before
    /// Barclay sees the command line, even for help and parser errors.
    #[cold]
    fn current_text(self) -> std::borrow::Cow<'static, str> {
        use crate::config_factory_native::{argumentDefault, getGATKConfig, restrictedReadFilters};
        let page = self.text();
        if !matches!(self, Self::CountReads | Self::CountBases | Self::FlagStat
            | Self::ExampleReadWalkerWithReference | Self::ExamplePartialReadWalker
            | Self::ExamplePostTraversalPythonExecutor | Self::ExampleStreamingPythonExecutor
            | Self::PrintReads | Self::LocalAssembler | Self::PrintReadsHeader | Self::GetSampleName | Self::FastaReferenceMaker
            | Self::VariantsToTable)
        {
            return page.into();
        }
        let Some(config) = getGATKConfig() else { return page.into() };
        let filters = restrictedReadFilters();
        let (page, conditional) = match (filters.as_deref(), page.split_once(Self::FILTER_HEADING)) {
            (Some(names), Some((common, groups))) => (common, Some((names, groups))),
            _ => (page, None),
        };
        let mut out = String::with_capacity(page.len());
        for block in page.split_inclusive("\n\n") {
            // Only --read-filter lists all discovered classes. The disable
            // option lists tool defaults, and the inverse option lists none.
            if let Some(names) = filters.as_deref() {
                if block.starts_with("--read-filter,") {
                    if let Some((prefix, _)) = block.split_once("Possible values: {") {
                        out.push_str(prefix);
                        Self::append_filter_values(&mut out, names);
                        out.push_str("\n\n");
                        continue;
                    }
                }
            }
            let value = block.trim_start_matches('\n').strip_prefix("--")
                .and_then(|key| key.split([',', ' ']).next())
                .and_then(|key| argumentDefault(&config, key));
            // The usage formatter can break the line between "Default"
            // and "value:". Keep the surrounding indentation verbatim.
            if let Some(value) = value {
                if let Some((before, rest)) = block.rsplit_once("value: ") {
                    if let Some((_, after)) = rest.split_once(". ") {
                        out.push_str(before);
                        out.push_str("value: ");
                        out.push_str(value);
                        out.push_str(". ");
                        out.push_str(after);
                        continue;
                    }
                }
            }
            out.push_str(block);
        }
        if let Some((names, groups)) = conditional {
            Self::append_filter_groups(&mut out, groups, |name| names.contains(&name));
        }
        out.into()
    }

    const FILTER_HEADING: &'static str = "Conditional Arguments for readFilter:\n\n";

    // Barclay wraps descriptions in columns 31..120. The released filter
    // names are ASCII, already sorted ignoring case by the descriptor.
    #[cold]
    fn append_filter_values(out: &mut String, names: &[&str]) {
        if names.is_empty() {
            out.push_str("Any value allowed");
            return;
        }
        const INDENT: &str = "                              ";
        out.push_str("Possible values: {");
        let mut column = out.rsplit_once('\n').map_or(out.len(), |(_, line)| line.len());
        for (i, name) in names.iter().enumerate() {
            if i != 0 {
                if column + 1 + name.len() + 1 > 120 {
                    out.push('\n');
                    out.push_str(INDENT);
                    column = INDENT.len();
                } else {
                    out.push(' ');
                    column += 1;
                }
            }
            out.push_str(name);
            out.push(if i + 1 == names.len() { '}' } else { ',' });
            column += name.len() + 1;
        }
        out.push(' ');
    }

    #[cold]
    fn append_filter_groups(out: &mut String, groups: &str, include: impl Fn(&str) -> bool) {
        const OWNER: &str = "Valid only if \"";
        let mut heading = Self::FILTER_HEADING;
        for group in groups.split(OWNER).skip(1) {
            let Some((name, _)) = group.split_once('"') else { continue };
            if include(name) {
                out.push_str(heading);
                heading = "";
                out.push_str(OWNER);
                out.push_str(group);
            }
        }
    }

    pub(crate) fn print_parse_error_usage(self) {
        if !matches!(self, Self::GermlineCNV(_)) {
            eprintln!("{}", self.current_text());
        }
    }

    /// After plugin resolution these commands have no active read filter
    /// with conditional arguments when a required argument is missing.
    #[cold]
    pub(crate) fn print_header_argument_error_usage(self, class: &str) {
        if class.ends_with("$MissingArgument") {
            if let Some((common, _)) = self.current_text().split_once(Self::FILTER_HEADING) {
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
    pub(crate) fn print_read_filter_usage(
        self,
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) {
        use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
        let defaults: &[&str] = match self {
            #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
            Self::FilterAlignmentArtifacts if !args.getDisableToolDefaultReadFilters() => {
                crate::filter_alignment_artifacts::getDefaultReadFilters()
            }
            _ => &[],
        };
        self.print_filter_usage(args, |name| {
            defaults.contains(&name) && !args.getUserDisabledReadFilterNames().iter().any(|item| item == name)
        });
    }

    #[cold]
    pub(crate) fn print_filter_usage(
        self,
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
        include_default: impl Fn(&str) -> bool,
    ) {
        use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
        let page = self.current_text();
        let Some((common, groups)) = page.split_once(Self::FILTER_HEADING) else {
            eprintln!("{page}");
            return;
        };
        let enabled = args.getUserEnabledReadFilterNames();
        let inverted = args.getUserEnabledInvertedReadFilterNames();
        let mut text = common.to_owned();
        Self::append_filter_groups(&mut text, groups, |name| {
            enabled.iter().chain(inverted).any(|item| item == name)
                || include_default(name)
        });
        eprintln!("{text}");
    }

    /// Barclay returns before required checks and CommandLineProgram startup.
    /// Only a version request discovered during parsing (e.g. an arguments
    /// file) reaches this branch. Main handles raw version flags separately.
    pub(crate) fn handle_special_arguments(
        self,
        parsed: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> crate::failure::HtsResult<bool> {
        if let Self::Embedded(_, full) = self {
            checkHelpOperands(parsed)?;
            if parsed.get("help") == Some("true") && parsed.get("showHidden") == Some("true") {
                eprint!("{full}");
                println!("Tool returned:\n0");
                return Ok(true);
            }
        }
        // Argument files can introduce a second explicit help operand
        // after Main has scanned the original command line.
        if matches!(self, Self::GenomicsDBImport | Self::GenotypeGVCFs
            | Self::VCFComparator | Self::CountReads | Self::CountBases
            | Self::ExampleReadWalkerWithReference | Self::ExamplePartialReadWalker
            | Self::ExamplePostTraversalPythonExecutor | Self::ExampleStreamingPythonExecutor
            | Self::CountReadsSpark | Self::CountBasesSpark | Self::FlagStatSpark
            | Self::FlagStat | Self::LocalAssembler | Self::PrintReads | Self::PrintReadsHeader | Self::GetSampleName | Self::SplitReads
            | Self::CountBasesInReference | Self::CountVariants | Self::SplitIntervals | Self::VariantsToTable | Self::FilterMutectCalls
            | Self::CompareReferences | Self::CheckReferenceCompatibility | Self::FastaReferenceMaker)
            || self.file_help_operands()
        {
            checkHelpOperands(parsed)?;
        }
        #[cfg(feature = "gkl-bgzf")]
        if matches!(self, Self::CombineGVCFs | Self::ReblockGVCF) {
            checkHelpOperands(parsed)?;
        }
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
            if matches!(self, Self::VCFComparator) && parsed.get("showHidden") == Some("true") {
                // VCFComparator has one @Hidden argument, between output and pedigree.
                const HIDDEN: &str = "--output-warnings <GATKPath>  Output warnings to a file, useful for testing  Default value: null. \n\n";
                if let Some((before, after)) = self.text().split_once("--pedigree,") {
                    eprint!("{before}{HIDDEN}--pedigree,{after}");
                    println!("Tool returned:\n0");
                    return Ok(true);
                }
            }
            eprint!("{}", self.current_text());
        }
        println!("Tool returned:\n0");
        Ok(true)
    }
}

#[allow(non_snake_case)]
pub fn getToolDeprecationMessage(toolName: &str) -> Option<String> {
    crate::deprecated_tools_registry::DeprecatedToolsRegistry::getToolDeprecationInfo(toolName)
}

#[allow(non_snake_case)]
pub fn getUnknownCommandMessage<'a>(
    classes: impl IntoIterator<Item = &'a str>,
    command: &str,
) -> Result<String, crate::failure::Failure> {
    match getToolDeprecationMessage(command) {
        Some(message) => Ok(message),
        None => getSuggestedAlternateCommand(classes, command),
    }
}

#[allow(non_snake_case)]
pub fn getSuggestedAlternateCommand<'a>(
    classes: impl IntoIterator<Item = &'a str>,
    command: &str,
) -> Result<String, crate::failure::Failure> {
    use crate::failure::Failure;
    use ruhtsjdk::htsjdk::samtools::util::StringUtil;
    const HELP_SIMILARITY_FLOOR: i32 = 7;
    const MINIMUM_SUBSTRING_LENGTH: usize = 5;

    let allow_substring = command.encode_utf16().take(MINIMUM_SUBSTRING_LENGTH).count()
        == MINIMUM_SUBSTRING_LENGTH;
    let mut best_distance = HELP_SIMILARITY_FLOOR;
    let mut candidates = Vec::new();
    let mut total = 0;
    for name in classes {
        total += 1;
        if name == command {
            return Err(Failure(3, format!("java.lang.RuntimeException: Command matches: {command}")));
        }
        let distance = if name.starts_with(command) || allow_substring && name.contains(command) {
            0
        } else {
            // StringUtil charges four per deleted byte. Two necessary deletions
            // cannot beat the threshold, even with free adjacent swaps.
            if name.is_ascii() && command.len().saturating_sub(name.len()) >= 2 {
                continue;
            }
            StringUtil::levenshteinDistance(command, name, 0, 2, 1, 4).map_err(|error| {
                Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: {error}"))
            })?
        };
        if distance < best_distance {
            best_distance = distance;
            candidates.clear();
        }
        if distance == best_distance && distance < HELP_SIMILARITY_FLOOR {
            candidates.push(name);
        }
    }
    let mut message = format!("'{command}' is not a valid command.\n");
    if !candidates.is_empty() && !(best_distance == 0 && candidates.len() == total) {
        message.push_str(if candidates.len() == 1 {
            "Did you mean this?\n"
        } else {
            "Did you mean one of these?\n"
        });
        for name in candidates {
            message.push_str("        ");
            message.push_str(name);
        }
    }
    Ok(message)
}

/// Main.setupConfigAndExtractProgram initializes configuration even when
/// the request returns before a tool is instantiated. Normal dispatch leaves
/// the configuration scope to the tool so no file is loaded twice.
#[allow(non_snake_case)]
pub(crate) fn globalRequest(
    argv: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    let first = argv.first().and_then(|arg| arg.as_ref().to_str());
    globalRequestFor(first, argv)
}

// A library call already has the command name separately. Its first option
// is not the command, and --help there requests that tool's own usage.
#[allow(non_snake_case)]
pub(crate) fn namedRequest(
    name: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    globalRequestFor(Some(name), args).or_else(|| toolHelp(name, args))
}

/// Library callers pass the tool name separately from the command arguments.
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

#[allow(non_snake_case)]
pub(crate) fn parseArgsForConfigSetup(
    args: &[impl AsRef<std::ffi::OsStr>],
) -> crate::failure::HtsResult<crate::config_factory_native::Scope> {
    // Keep settings alive until the command or help request returns.
    crate::config_factory_native::initializeConfigurationsFromCommandLineArgs(args)
}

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
    let _config = match parseArgsForConfigSetup(argv) {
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

#[allow(non_snake_case)]
pub(crate) fn handleGlobalRequest(argv: &[std::ffi::OsString]) -> Option<ExitCode> {
    globalRequest(argv).map(crate::variant_walker::native::report)
}

/// Ordinary command lines do not load the usage pages or parse arguments twice.
/// A help request still goes through Barclay. An unknown switch must fail even
/// when help is present, while a missing required input must not start a walker.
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

impl ToolUsage {
    pub(crate) fn file_help_operands(self) -> bool {
        matches!(self, Self::FindBadGenomicKmersSpark | Self::PathSeqScoreSpark | Self::PathSeqBuildKmers | Self::PathSeqBuildReferenceTaxonomy | Self::DumpTabixIndex | Self::PrintFileDiagnostics
            | Self::CreateHadoopBamSplittingIndex | Self::CompareIntervalLists
            | Self::SplitCRAM | Self::CRAMIssue8768Detector
            | Self::IndexFeatureFile | Self::PrintBGZFBlockInformation | Self::GatherVcfsCloud)
    }
}

#[allow(non_snake_case)]
fn checkHelpOperands(
    parsed: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
) -> crate::failure::HtsResult<()> {
    if parsed.values("help").len() > 1 {
        return Err(crate::failure::Failure(3, concat!(
            "joptsimple.MultipleArgumentsForOptionException: Found multiple arguments ",
            "for option h/help, but you asked for only one"
        ).into()));
    }
    Ok(())
}

/// Bind Spark example arguments before starting a Spark context.
pub(crate) fn run_spark_example(
    name: &str,
    argv: &[impl AsRef<std::ffi::OsStr>],
    specs: &[rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec<'static>],
    run: impl FnOnce(
        &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> crate::failure::HtsResult<()>,
) -> std::process::ExitCode {
    use crate::flow_based_argument_collection_native::{integerArg, non_nullable};
    let usage = ToolUsage::from_pages(name);
    crate::queryname_sam::run_cli_with_usage(
        argv,
        specs,
        crate::gkl_bgzf::Level::Writer,
        usage,
        |a| {
            (|| -> crate::failure::HtsResult<_> {
                let level = crate::logging_utils::bindVerbosity(a.get("verbosity"))?;
                let retries = crate::read_walker_native::bindReadRetries(a)?;
                crate::read_input_argument_collection::bindReadValidationStringency(a)?;
                for raw in a.values("metric-accumulation-level") {
                    crate::metric_accumulation_level::MetricAccumulationLevel::parse(raw)?;
                }
                for field in [
                    "num-reducers",
                    "bam-partition-size",
                    "splitting-index-granularity",
                ] {
                    if a.get(field) == Some("null") {
                        return Err(non_nullable(field));
                    }
                }
                crate::gatk_spark_tool::bamPartitionSplitSize(a)?;
                crate::reads_spark_sink::validateArguments(a)?;
                for field in [
                    "read-shard-size",
                    "max-depth-per-sample",
                    "variantShardSize",
                ] {
                    if a.get(field) == Some("null") {
                        return Err(non_nullable(&format!("{field}/{field}")));
                    }
                    integerArg(a, field, 0)?;
                }
                Ok((level, retries))
            })()
            .inspect_err(|e| {
                if e.0 == 1 {
                    if let Some(u) = usage {
                        if a.has("sharded-output") && a.has("output-shard-tmp-dir") {
                            u.print_read_interval_error_usage(a, e);
                        } else {
                            u.print_parse_error_usage();
                        }
                    }
                }
            })
        },
        |a, _, (level, retries)| {
            crate::logging_utils::withBoundVerbosity(level, || {
                if retries < 0 {
                    return Err(crate::failure::Failure(
                        3,
                        "java.lang.IllegalArgumentException: maxRetries must be >= 0".into(),
                    ));
                }
                run(a)
            })
        },
    )
}

fn page(name: &str, show_hidden: bool) -> Option<&'static str> {
    include!(concat!(env!("OUT_DIR"), "/tool_usage.rs"))
}

/// An arguments file can supply a special request after Main has dispatched
/// the tool. Reuse the bundled page without reopening the arguments file.
pub(crate) fn handle_file_request(
    name: &str,
    parsed: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
) -> crate::failure::HtsResult<bool> {
    checkHelpOperands(parsed)?;
    if parsed.get("help") == Some("true") {
        let text = page(name, parsed.get("showHidden") == Some("true"))
            .ok_or_else(|| crate::failure::Failure(3, format!("Missing usage page for {name}")))?;
        eprint!("{text}");
    } else if parsed.get("version") == Some("true") {
        eprintln!("Version:4.7.0.0");
    } else {
        return Ok(false);
    }
    println!("Tool returned:\n0");
    Ok(true)
}

#[cold]
#[allow(non_snake_case)]
fn renderToolHelp(
    name: &str,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> Option<crate::failure::HtsResult<()>> {
    use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, CommandLineArgumentParser};

    let native_read_options = matches!(name, "CountReads" | "CountBases" | "FlagStat"
        | "PrintReads" | "LocalAssembler" | "PrintReadsHeader" | "GetSampleName" | "FastaReferenceMaker");
    // Reader configuration determines which filter options are registered.
    // Leave configured help to the same reader parser, so the file is read
    // once and unused annotation packages do not reject a valid request.
    if (native_read_options || name == "VariantsToTable")
        && (args.iter().any(|arg| arg.as_ref() == "--gatk-config-file")
            || std::path::Path::new("GATKConfig.properties").exists())
    {
        return None;
    }
    let standard = page(name, false)?;
    let complete = page(name, true)?;
    let args = args.iter().map(|arg| arg.as_ref().to_str().map(str::to_owned)).collect::<Option<Vec<_>>>()?;
    // Include hidden declarations, but not examples in the preamble.
    let (_, declarations) = complete.split_once("Version:4.7.0.0\n")?;
    let mut specs: Vec<_> = declarations.lines().filter_map(|line| {
        let (aliases, rest) = line.strip_prefix("--")?.split_once(" <")?;
        if aliases.contains(' ') {
            return None;
        }
        let (long, short) = aliases.split_once(",-").unwrap_or((aliases, ""));
        Some(ArgumentSpec::new(long, short, rest.starts_with("Boolean>"), false))
    }).collect();
    let comparator = name == "VCFComparator";
    if comparator {
        // A help-shaped token can also be a value, or a flag set to false.
        // The usage page omits repeated aliases and collection/tag metadata.
        // Retain documented options for true help, but use the same binding
        // rules as normal execution for the tool's registered options.
        let native = crate::vcf_comparator::argumentSpecs();
        for spec in &mut specs {
            if let Some(field) = native.iter().find(|field| field.name == spec.name) {
                *spec = *field;
            }
        }
    }
    let parser = CommandLineArgumentParser::new(&specs);
    // A false or consumed help token falls through to the command. Leave
    // configuration, nested argument files and list expansion to that one
    // parse, including deduplication across repeated --arguments_file.
    let file_command = matches!(name, "FindBadGenomicKmersSpark" | "PathSeqScoreSpark" | "PathSeqBuildKmers" | "PathSeqBuildReferenceTaxonomy" | "DumpTabixIndex" | "PrintFileDiagnostics"
        | "CreateHadoopBamSplittingIndex" | "CompareIntervalLists"
        | "SplitCRAM" | "CRAMIssue8768Detector"
        | "IndexFeatureFile" | "PrintBGZFBlockInformation" | "GatherVcfsCloud");
    let walker_command = native_read_options || matches!(name,
        "CountReadsSpark" | "CountBasesSpark" | "FlagStatSpark"
        | "CountBasesInReference" | "SplitReads"
        | "CountVariants" | "SplitIntervals" | "VariantsToTable"
        | "CompareReferences" | "CheckReferenceCompatibility");
    let joint_command = matches!(name, "GenomicsDBImport" | "GenotypeGVCFs"
        | "CombineGVCFs" | "ReblockGVCF");
    let count_command = matches!(name,
        "CollectReadCounts" | "CollectAllelicCounts" | "CollectAllelicCountsSpark");
    let scan_only = comparator || file_command || walker_command || joint_command || count_command;
    let scanned = scan_only.then(|| parser.parseOptionSet(&args));
    // These commands bind all documented options. Their native parser
    // retains aliases omitted by the help page in missing-value diagnostics.
    if (file_command || native_read_options) && matches!(&scanned, Some(Err(_))) {
        return None;
    }
    if let Some(Ok(parsed)) = &scanned {
        // Let the count commands' Barclay parser check ambiguous flags in
        // lookup order, before expanding argument files or opening inputs.
        if count_command && (parsed.values("help").len() > 1 || parsed.values("showHidden").len() > 1) {
            return None;
        }
        if parsed.values("help").len() <= 1 && parsed.get("help") != Some("true") {
            return None;
        }
    }
    let _config = match parseArgsForConfigSetup(&args) {
        Ok(scope) => scope,
        Err(error) => return Some(Err(error)),
    };
    if crate::config_factory_native::firstNonDefaultSetting().is_some() {
        return None;
    }
    let parsed = match scanned.unwrap_or_else(|| parser.parseArguments(&args)) {
        Ok(parsed) => parsed,
        Err(error) => {
            eprintln!("{standard}");
            return Some(Err(crate::failure::Failure(1, error.to_string())));
        }
    };
    if scan_only {
        if let Err(error) = checkHelpOperands(&parsed) {
            return Some(Err(error));
        }
    }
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
#[allow(non_snake_case)]
pub(crate) fn readTool(name: &str) -> Option<fn(&[std::ffi::OsString]) -> ExitCode> {
    use crate::read_walker_native::sam::SAMWriterReadWalker;
    Some(match name {
        "CountReads" => |args| crate::read_walker_native::run_os("CountReads", args),
        "CountBases" => |args| crate::read_walker_native::run_os("CountBases", args),
        "FlagStat" => |args| crate::read_walker_native::run_os("FlagStat", args),
        "GetSampleName" => crate::get_sample_name_native::run_os,
        #[cfg(feature = "preview-file-tools")]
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

pub(crate) fn uses_spark_driver(tool: &str) -> bool {
    matches!(tool, "CountReadsSpark" | "CountBasesSpark" | "CountVariantsSpark" | "FlagStatSpark" | "PrintVariantsSpark"
            | "PrintReadsSpark" | "SortSamSpark" | "RevertSamSpark"
            | "MarkDuplicatesSpark" | "CompareDuplicatesSpark" | "PileupSpark"
            | "ExtractOriginalAlignmentRecordsByNameSpark"

            | "CalcMetadataSpark" | "ExtractSVEvidenceSpark" | "FindBreakpointEvidenceSpark"
            | "ApplyBQSRSpark"
            | "BaseRecalibratorSpark"
            | "BQSRPipelineSpark"
            | "CollectQualityYieldMetricsSpark" | "CollectInsertSizeMetricsSpark" | "CollectMultipleMetricsSpark"
            | "MeanQualityByCycleSpark"
            | "QualityScoreDistributionSpark" | "CollectBaseDistributionByCycleSpark")
}

pub(crate) fn validation_known_tool(tool: &str) -> bool { usage::knownProgram(tool) }

#[cfg(feature = "native-picard")]
pub(crate) fn validation_picard_tool(tool: &str) -> Option<&'static str> { usage::picardTool(tool) }

/// Only inspect special flags for an unavailable command. Argument files
/// must stay unopened, and an unknown option can consume the next token.
fn unavailable_help(args: &[std::ffi::OsString]) -> crate::failure::HtsResult<bool> {
    use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;
    if !args.iter().any(|a| matches!(a.to_str(), Some("-h" | "--h" | "-help" | "--help"))) {
        return Ok(false);
    }
    let Some(raw) = args.iter().map(|a| a.to_str().map(str::to_owned)).collect::<Option<Vec<_>>>() else {
        return Ok(false);
    };
    let Ok(options) = CommandLineArgumentParser::new(&[]).parseOptionSet(&raw) else {
        return Ok(false);
    };
    if options.names().any(|name| !matches!(name, "help" | "showHidden")) {
        return Ok(false);
    }
    let consumed = options.occurrences().map(|(_, value)| 1 + usize::from(value.is_some())).sum::<usize>();
    if consumed != raw.len() {
        return Ok(false);
    }
    checkHelpOperands(&options)?;
    Ok(options.get("help") == Some("true"))
}

/// The UTF-8 launcher converts OS arguments to strings before dispatch.
/// Keep the original allocation for valid arguments. In particular, a
/// malformed argument is still a value and must not shift option binding.
#[doc(hidden)]
pub fn command_line_arguments() -> impl Iterator<Item = std::ffi::OsString> {
    env::args_os().skip(1).map(|arg| decode_argument(arg).into())
}

#[cfg(feature = "native-picard")]
use rupicard::cli::decode_argument;

#[cfg(not(feature = "native-picard"))]
fn decode_argument(arg: std::ffi::OsString) -> String {
    arg.into_string().unwrap_or_else(|raw| {
        let mut input = raw.as_encoded_bytes();
        let mut text = String::with_capacity(input.len());
        while let Err(error) = std::str::from_utf8(input) {
            let (valid, tail) = input.split_at(error.valid_up_to());
            text.push_str(std::str::from_utf8(valid).expect("valid UTF-8 prefix"));
            text.push('\u{fffd}');
            // The JDK consumes a surrogate encoding as one malformed unit.
            let width = match tail {
                [0xed, 0xa0..=0xbf, 0x80..=0xbf, ..] => 3,
                [0xed, 0xa0..=0xbf, ..] => 2,
                _ => error.error_len().unwrap_or(tail.len()),
            };
            input = &tail[width..];
        }
        text.push_str(std::str::from_utf8(input).expect("valid UTF-8 suffix"));
        text
    })
}

#[allow(non_snake_case)]
pub fn mainEntry() -> ExitCode {
    // Older launchers set these two native markers. Neither selects a backend.
    if env::var_os("RUGATK_BACKEND").is_some_and(|v| v != "rust" && v != "jvm-free") {
        eprintln!("Backend selection is unavailable. Unset RUGATK_BACKEND.");
        return ExitCode::FAILURE;
    }
    let argv: Vec<_> = command_line_arguments().collect();
    for arg in &argv {
        let name = arg.as_encoded_bytes().split(|&b| b == b'=').next().unwrap_or_default();
        if let Ok(name @ ("--java-options" | "--debug-port" | "--debug-suspend")) =
            std::str::from_utf8(name)
        {
            eprintln!("Unsupported launcher option: {name}");
            return ExitCode::from(3);
        }
    }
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
    // Use the same ordered registry for --list and for the dispatch guard.
    {
        use crate::read_walker_native::sam::SAMWriterReadWalker;
        use usage::{TOOLS, toolNames};
        if args.is_empty() && tool == "--list" {
            println!("{}", toolNames());
            return ExitCode::SUCCESS;
        }
        #[cfg(feature = "native-picard")]
        if let Some(name) = usage::picardTool(tool) {
            let _config = match parseArgsForConfigSetup(&argv) {
                Ok(scope) => scope,
                Err(error) => return crate::variant_walker::native::report(Err(error)),
            };
            return crate::picard_command_line_program_executor::instanceMain(name, argv.into_iter().skip(1));
        }
        if let Some(status) = crate::example_walkers::run_os(tool, args) {
            return status;
        }
        if let Some(status) = crate::example_read_walkers::run_os(tool, args) {
            return status;
        }
        #[cfg(feature = "preview-file-tools")]
        if tool == "ExampleVariantWalkerSpark" {
            return crate::variant_walker_spark::example::run_os(args);
        }
        if let Some(status) = crate::example_metrics::run_os(tool, args) {
            return status;
        }
        #[cfg(feature = "preview-file-tools")]
        if let Some(status) = crate::example_interval_walker::run_os(tool, args) {
            return status;
        }
        let Some(entry) = TOOLS.iter().find(|info| info.name == tool) else {
            if usage::knownProgram(tool) {
                let help = match unavailable_help(args) {
                    Ok(help) => help,
                    Err(error) => return crate::variant_walker::native::report(Err(error)),
                };
                eprintln!("{tool} is not available in the JVM-free build");
                if help {
                    eprintln!("{}", VERSION_LINES[0]);
                    eprintln!("Use --list to see registered commands.");
                }
                return ExitCode::from(69);
            }
            let _config = match parseArgsForConfigSetup(&argv) {
                Ok(scope) => scope,
                Err(error) => return crate::variant_walker::native::report(Err(error)),
            };
            usage::printUsage(std::io::stderr());
            let error = match getUnknownCommandMessage(usage::names(), tool) {
                Ok(message) => crate::variant_walker::native::user(message),
                Err(error) => error,
            };
            return crate::variant_walker::native::report(Err(error));
        };
        if let Some(reason) = entry.help_only {
            return crate::variant_walker::native::report(
                usage::component_request(entry, args, reason),
            );
        }
        if let Some(result) = toolHelp(tool, args) {
            return crate::variant_walker::native::report(result);
        }
        if let Some(run) = readTool(tool) {
            return run(args);
        }
        match tool {
            #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
            "FilterAlignmentArtifacts" => return crate::filter_alignment_artifacts::run_os(args),
            "LocalAssembler" => return crate::local_assembler::run_os(args),
            "FilterMutectCalls" => return crate::filter_mutect_calls_native::run_os(args),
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
            "ReblockGVCF" => return crate::reblock_gvcf::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "GnarlyGenotyper" => return crate::gnarly_genotyper::run_os(args),
            "BaseRecalibrator" => return crate::base_recalibrator::native::run_os(args),
            "GatherBQSRReports" => return crate::gather_bqsr_reports::run_os(args),
            "CheckReferenceCompatibility" => return crate::check_reference_compatibility::run_os(args),
            #[cfg(feature = "preview-file-tools")]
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
            #[cfg(all(feature = "gkl-bgzf", feature = "bwa-index", target_os = "linux", target_arch = "x86_64"))]
            "StructuralVariationDiscoveryPipelineSpark" =>
                return crate::structural_variation_discovery_pipeline_spark::assembly::run_cli_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "DiscoverVariantsFromContigAlignmentsSAMSpark" =>
                return crate::discover_variants_from_contig_alignments_sam_spark::run_cli_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "SvDiscoverFromLocalAssemblyContigAlignmentsSpark" =>
                return crate::sv_discover_from_local_assembly::run_cli_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "CpxVariantReInterpreterSpark" => return crate::cpx_variant_reinterpreter::run_cli_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "StructuralVariantDiscoverer" => return crate::structural_variant_discoverer::run_cli_os(args),
            _ if uses_spark_driver(tool) =>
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
            "PathSeqBuildReferenceTaxonomy" => return crate::pathseq_build_reference_taxonomy::run_os(args),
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
            #[cfg(feature = "preview-file-tools")]
            "HtsgetReader" => return crate::htsget_reader::run_os(args),
            "CompareBaseQualities" => return crate::compare_base_qualities::run_cli_os(args),
            "PrintDistantMates" => return crate::print_distant_mates::run_cli_os(args),
            "GatherVcfsCloud" => return crate::gather_vcfs_cloud::run_cli_os(args),
            "TransferReadTags" => return crate::transfer_read_tags::run_cli_os(args),
            "PostProcessReadsForRSEM" => return crate::post_process_reads_for_rsem::run_cli_os(args),
            "FastaReferenceMaker" => return crate::fasta_reference_maker::run_os(args),
            "FastaAlternateReferenceMaker" => return crate::fasta_alternate_reference_maker::run_os(args),
            "IndexFeatureFile" => return crate::index_feature_file::run_cli_os(args),
            "CountFalsePositives" => return crate::count_false_positives::run_cli_os(args),
            "MergeMutect2CallsWithMC3" => return crate::merge_mutect2_calls_with_mc3::run_cli_os(args),
            "Concordance" => return crate::concordance::run_cli_os(args),
            "ReferenceBlockConcordance" => return crate::reference_block_concordance::run_cli_os(args),
            "EvaluateInfoFieldConcordance" => return crate::evaluate_info_field_concordance::run_cli_os(args),
            "CountVariants" => return count_variants::run_cli_os(args),
            "Mutect2" => return crate::mutect2::run_cli_os(args),
            "HaplotypeCaller" => return crate::haplotype_caller_engine_native::run_cli_os(args),
            "HaplotypeCallerSpark" => return crate::haplotype_caller_spark::run_cli_os(args),
            "ReadsPipelineSpark" => return crate::reads_pipeline_spark::run_os(args),
            #[cfg(feature = "gkl-bgzf")]
            "RampedHaplotypeCaller" => return crate::ramped_haplotype_caller::run_cli_os(args),
            "FindBadGenomicKmersSpark" => return crate::find_bad_genomic_kmers_cli::run_os(args),
            "PathSeqBuildKmers" => return crate::pathseq_build_kmers::run_os(args),
            "PathSeqScoreSpark" => return crate::pathseq_score_spark::run_os(args),
            "CountBasesInReference" => return crate::count_bases_in_reference::run_os(args),
            _ => {}
        }
    }
    if matches!(tool, "GenomicsDBImport" | "GenotypeGVCFs") {
        let usage = if tool == "GenotypeGVCFs" {
            ToolUsage::GenotypeGVCFs
        } else {
            ToolUsage::GenomicsDBImport
        };
        let parsed = match crate::joint_arguments::parse_os(tool, args) {
            Ok(parsed) => parsed,
            Err(error) => {
                if matches!(error, crate::joint_arguments::ArgumentError::User(_)) {
                    usage.print_parse_error_usage();
                    handleUserException(&error.to_string());
                } else {
                    eprintln!("{error}");
                }
                return ExitCode::from(error.exit_code());
            }
        };
        // A true help switch introduced by a nested arguments file did
        // not pass through toolHelp. Stop before opening any inputs.
        if matches!(parsed.action, crate::joint_arguments::Action::Help) {
            return crate::variant_walker::native::report(
                usage.handle_special_arguments(&parsed.parsed).map(|_| ()),
            );
        }
        if matches!(parsed.action, crate::joint_arguments::Action::Version) {
            printVersionInfo();
            return ExitCode::SUCCESS;
        }
        let result = match tool {
            "GenotypeGVCFs" => crate::genotype_gvcfs_native::run(&parsed),
            _ => crate::genomicsdb_import_native_cli::run(&parsed),
        };
        return match result {
            Ok(()) => ExitCode::SUCCESS,
            Err(error) => {
                // A GenomicsDB bootstrap I/O failure has exit code 1 like
                // a command-line error, but has no UserException banner.
                if matches!(error.0, 1 | 2) && !error.1.starts_with("java.io.IOException: ") {
                    handleUserException(&error.1);
                } else {
                    eprintln!("{error}");
                }
                ExitCode::from(error.0)
            }
        };
    }
    eprintln!("unknown native tool or option: {tool}");
    ExitCode::FAILURE
}

/// Preserve the CLI status for embedding callers of the previous entry point.
#[doc(hidden)]
pub fn finish_cli(status: ExitCode) -> ExitCode {
    status
}

#[allow(non_snake_case)]
mod usage {
    use crate::copy_number_program_group::CopyNumberProgramGroup;
    use crate::coverage_analysis_program_group::CoverageAnalysisProgramGroup;
    #[cfg(feature = "preview-file-tools")]
    use crate::example_program_group::ExampleProgramGroup;
    use crate::flow_based_program_group::FlowBasedProgramGroup;
    use crate::methylation_program_group::MethylationProgramGroup;
    use crate::metagenomics_program_group::MetagenomicsProgramGroup;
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
        // A named entry can describe a partial library implementation without
        // accepting file arguments until the end-to-end driver is connected.
        pub(super) help_only: Option<&'static str>,
        #[cfg(feature = "native-picard")]
        picard: bool,
    }

    const NEEDS_SV_ASSEMBLY: Option<&str> = if cfg!(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64")) {None} else {Some("Local assembly requires the Linux x86-64 bwa-index build feature.")};
    const NEEDS_BGZF: Option<&str> = if cfg!(feature = "gkl-bgzf") {
        None
    } else {
        Some("File processing requires the gkl-bgzf build feature.")
    };

    macro_rules! program {
        (@gap) => { None };
        (@gap $reason:expr) => { $reason };
        ($name:literal,$group:ident,$stage:ident,$summary:literal $(, help_only = $gap:expr)?) => {
            CommandLineProgramProperties {
                name: $name,
                group: $group::getName(),
                description: $group::getDescription(),
                stage: Stage::$stage,
                oneLineSummary: $summary,
                help_only: program!(@gap $($gap)?),
                #[cfg(feature = "native-picard")]
                picard: false,
            }
        };
    }

    // Keep names when a build option excludes their entry from the dispatch
    // table. These names must neither run nor appear in native usage.
    macro_rules! programs {
        ($($(#[$condition:meta])* program!($name:literal, $group:ident, $stage:ident, $summary:literal $(, help_only = $gap:expr)?),)*) => {
            pub(super) const TOOLS: &[CommandLineProgramProperties] = &[
                $($(#[$condition])* program!($name, $group, $stage, $summary $(, help_only = $gap)?),)*
            ];
            const KNOWN_GATK_PROGRAMS: &[&str] = &[$($name),*];
        };
    }

    #[rustfmt::skip]
    programs! {
        program!("CpxVariantReInterpreterSpark", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Tries to extract simple variants from a provided GATK-SV CPX.vcf", help_only = NEEDS_BGZF),
        program!("SvDiscoverFromLocalAssemblyContigAlignmentsSpark", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Examines aligned contigs from local assemblies and calls structural variants or their breakpoints", help_only = NEEDS_BGZF),
        program!("StructuralVariantDiscoverer", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Examines aligned contigs from local assemblies and calls structural variants or their breakpoints", help_only = NEEDS_BGZF),
        program!("DiscoverVariantsFromContigAlignmentsSAMSpark", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Examines aligned contigs from local assemblies and calls structural variants", help_only = NEEDS_BGZF),
        program!("FindBreakpointEvidenceSpark", StructuralVariantDiscoveryProgramGroup, Beta, "(Internal) Produces local assemblies of genomic regions that may harbor structural variants", help_only = NEEDS_SV_ASSEMBLY),
        program!("HaplotypeCaller", ShortVariantDiscoveryProgramGroup, Stable, "Call germline SNPs and indels via local re-assembly of haplotypes"),
        program!("HaplotypeCallerSpark", ShortVariantDiscoveryProgramGroup, Beta, "HaplotypeCaller on Spark"),
        program!("ReadsPipelineSpark", ShortVariantDiscoveryProgramGroup, Beta, "Runs BWA (if specified), MarkDuplicates, BQSR, and HaplotypeCaller on unaligned or aligned reads to generate a VCF."),
        program!("LocalAssembler", CoverageAnalysisProgramGroup, Beta, "Local assembler for SVs"),
        program!("Mutect2", ShortVariantDiscoveryProgramGroup, Stable, "Call somatic SNVs and indels via local assembly of haplotypes"),
        program!("RampedHaplotypeCaller", ShortVariantDiscoveryProgramGroup, Experimental, "Call germline SNPs and indels via local re-assembly of haplotypes (ramped version)", help_only = NEEDS_BGZF),
        program!("StructuralVariationDiscoveryPipelineSpark", StructuralVariantDiscoveryProgramGroup, Beta, "Runs the structural variation discovery workflow on a single sample", help_only = if NEEDS_SV_ASSEMBLY.is_some() { NEEDS_SV_ASSEMBLY } else { NEEDS_BGZF }),
        program!("FindBadGenomicKmersSpark", ReferenceProgramGroup, Beta, "Identifies sequences that occur at high frequency in a reference"),
        program!("PathSeqBuildKmers", MetagenomicsProgramGroup, Stable, "Builds set of host reference k-mers"),
        program!("PathSeqScoreSpark", MetagenomicsProgramGroup, Stable, "Step 3: Classifies pathogen-aligned reads and generates abundance scores"),
        program!("CountBases", CoverageAnalysisProgramGroup, Stable, "Count bases in a SAM/BAM/CRAM file"),
        program!("CountReads", CoverageAnalysisProgramGroup, Stable, "Count reads in a SAM/BAM/CRAM file"),
        program!("GenomicsDBImport", ShortVariantDiscoveryProgramGroup, Stable, "Import VCFs to GenomicsDB"),
        program!("GenotypeGVCFs", ShortVariantDiscoveryProgramGroup, Stable, "Perform joint genotyping on one or more samples pre-called with HaplotypeCaller"),
        program!("CountVariants", VariantEvaluationProgramGroup, Stable, "Counts variant records in a VCF file, regardless of filter status."),
        program!("MergeMutect2CallsWithMC3", VariantEvaluationProgramGroup, Experimental, "UNSUPPORTED.  FOR EVALUATION ONLY. Merge M2 calls with MC"),
        program!("Concordance", VariantEvaluationProgramGroup, Stable, "Evaluate concordance of an input VCF against a validated truth VCF"),
        program!("PathSeqBuildReferenceTaxonomy", MetagenomicsProgramGroup, Stable, "Builds a taxonomy datafile of the microbe reference"),
        program!("CountBasesInReference", ReferenceProgramGroup, Stable, "Count the numbers of each base in a reference file"),
        program!("CountFalsePositives", VariantEvaluationProgramGroup, Beta, "Count PASS variants"),
        program!("FastaReferenceMaker", ReferenceProgramGroup, Stable, "Create snippets of a fasta file"),
        program!("FastaAlternateReferenceMaker", ReferenceProgramGroup, Stable, "Create an alternative reference by combining a fasta with a vcf."),
        program!("GetSampleName", DiagnosticsAndQCProgramGroup, Stable, "Emit a single sample name"),
        program!("IndexFeatureFile", OtherProgramGroup, Stable, "Creates an index for a feature file, e.g. VCF or BED file."),
        program!("FlagStat", DiagnosticsAndQCProgramGroup, Stable, "Accumulate flag statistics given a BAM file"),
        #[cfg(feature = "preview-file-tools")]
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
        #[cfg(all(feature = "bwa-index", feature = "gkl-bgzf", target_os = "linux", target_arch = "x86_64"))]
        program!("FilterAlignmentArtifacts", VariantFilteringProgramGroup, Experimental, "Filter alignment artifacts from a vcf callset."),
        program!("FilterMutectCalls", VariantFilteringProgramGroup, Stable, "Filter somatic SNVs and indels called by Mutect2"),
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
        #[cfg(feature = "preview-file-tools")]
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
        program!("ReblockGVCF", OtherProgramGroup, Stable, "Condenses homRef blocks in a single-sample GVCF"),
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
        #[cfg(feature = "preview-file-tools")]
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
    }

    // No data paths are opened by an entry that only exposes help.
    // Parsing special flags avoids mistaking --help false for a help request.
    pub(super) fn component_request(
        entry: &CommandLineProgramProperties,
        args: &[std::ffi::OsString],
        reason: &str,
    ) -> crate::failure::HtsResult<()> {
        use crate::failure::Failure;
        use rupicard_barclay::argparser::command_line_argument_parser::CommandLineArgumentParser;
        let name = entry.name;
        if args.iter().any(|s| matches!(s.to_str(), Some("-h" | "--h" | "-help" | "--help"))) {
            let raw = args.iter().map(|s| s.to_str().map(str::to_owned))
                .collect::<Option<Vec<_>>>()
                .ok_or_else(|| Failure(1, format!("{name} requires UTF-8 command arguments.")))?;
            let parser = CommandLineArgumentParser::new(&[]);
            let special = parser.parseOptionSet(&raw).map_err(|e| Failure(1, e.message))?;
            if special.get("help") == Some("true") {
                eprintln!("USAGE: {name} --help\n{}\nVersion:4.7.0.0\n\nHelp only. {reason}\nData requests exit with status 69.", entry.oneLineSummary);
                return Ok(());
            }
        }
        Err(Failure(69, format!("{name} is registered for help only. {reason}")))
    }

    pub(super) fn knownProgram(name: &str) -> bool {
        use rupicard_core::helpers::h_discover::PROGRAMS;
        // Additional upstream 4.7.0.0 names without any native entry, including
        // examples marked omitFromCommandLine. These are not alias targets.
        const UNAVAILABLE: &[&str] = &[
            "AnalyzeSaturationMutagenesis",
            "PathSeqBwaSpark",
            "PathSeqFilterSpark",
            "PathSeqPipelineSpark",
            #[cfg(not(feature = "gkl-bgzf"))]
            "ReblockGVCF",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleFeatureWalker",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleIntervalWalker",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleReadWalkerWithVariants",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleReadWalkerWithVariantsSpark",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleTwoPassVariantWalker",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleVariantWalker",
            #[cfg(not(feature = "preview-file-tools"))]
            "ExampleVariantWalkerSpark",
        ];
        KNOWN_GATK_PROGRAMS.contains(&name)
            || matches!(name, "ExampleAssemblyRegionWalker" | "ExampleAssemblyRegionWalkerSpark")
            || UNAVAILABLE.contains(&name)
            || PROGRAMS.iter().any(|program| program.name == name)
    }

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
                help_only: None,
                picard: true,
            })
        })
    }

    pub(super) fn names() -> impl Iterator<Item = &'static str> {
        let names = TOOLS.iter().map(|tool| tool.name);
        #[cfg(feature = "native-picard")]
        let names = names.chain(picardTools().map(|tool| tool.name));
        names
    }

    pub(super) fn toolNames() -> String {
        names().collect::<Vec<_>>().join("\n")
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
        if tool.help_only.is_some() {
            write!(out, "{RED}(HELP ONLY) ").unwrap();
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

#[cfg(test)]
mod partial_entry_tests {
    use super::usage::{component_request, names, printUsage, TOOLS};
    use std::ffi::OsString;

    #[test]
    fn local_assembler_has_a_single_data_route() {
        assert_eq!(names().filter(|name| *name == "LocalAssembler").count(), 1);
        assert!(TOOLS.iter().find(|t| t.name == "LocalAssembler").unwrap().help_only.is_none());
    }

    #[test]
    fn assembly_dispatch_requires_native_index_support(){
        let workflow=TOOLS.iter().find(|x|x.name=="StructuralVariationDiscoveryPipelineSpark").unwrap();
        assert_eq!(workflow.help_only.is_none(),cfg!(all(feature="bwa-index",feature="gkl-bgzf",target_os="linux",target_arch="x86_64")));
        let name="FindBreakpointEvidenceSpark";
        assert_eq!(names().filter(|n|*n==name).count(),1);
        assert!(super::uses_spark_driver(name));
        let item=TOOLS.iter().find(|x|x.name==name).unwrap();
        assert_eq!(item.help_only.is_none(),cfg!(all(feature = "bwa-index", target_os = "linux", target_arch = "x86_64")));
        if let Some(reason)=item.help_only{assert_eq!(component_request(item,&["-I".into(),"reads.bam".into()],reason).unwrap_err().0,69);}
    }

    #[test]
    fn each_component_has_one_marked_entry_and_cannot_accept_data() {
        let mut output = Vec::new();
        printUsage(&mut output);
        let usage = String::from_utf8(output).unwrap();
        for name in TOOLS.iter().filter(|t| t.help_only.is_some()).map(|t| t.name) {
            assert_eq!(names().filter(|n| *n == name).count(), 1);
            assert!(usage.lines().any(|line| line.contains(name) && line.contains("(HELP ONLY)")));
            let item = TOOLS.iter().find(|x| x.name == name).unwrap();
            let reason = item.help_only.unwrap();
            assert!(component_request(item, &["--help".into()], reason).is_ok());
            for args in [
                vec![],
                vec![OsString::from("-I"), "input.bam".into(), "-O".into(), "output.vcf".into()],
                vec!["--help".into(), "false".into()],
            ] {
                let err = component_request(item, &args, reason).unwrap_err();
                assert_eq!(err.0, 69);
                assert!(err.1.contains(reason) && err.1.contains(name));
            }
        }
    }

    #[test]
    fn callers_have_distinct_file_routes_and_honor_build_features() {
        for name in ["HaplotypeCaller", "HaplotypeCallerSpark", "FilterMutectCalls", "RampedHaplotypeCaller", "DiscoverVariantsFromContigAlignmentsSAMSpark",
                     "SvDiscoverFromLocalAssemblyContigAlignmentsSpark", "CpxVariantReInterpreterSpark", "StructuralVariantDiscoverer"] {
            assert_eq!(names().filter(|n| *n == name).count(), 1);
            let item = TOOLS.iter().find(|x| x.name == name).unwrap();
            let limited = !matches!(name, "HaplotypeCaller" | "HaplotypeCallerSpark" | "FilterMutectCalls") && !cfg!(feature = "gkl-bgzf");
            assert_eq!(item.help_only.is_some(), limited);
            if let Some(reason) = item.help_only {
                assert_eq!(component_request(item, &["-I".into(), "unused".into()], reason).unwrap_err().0, 69);
            }
        }
    }
}
