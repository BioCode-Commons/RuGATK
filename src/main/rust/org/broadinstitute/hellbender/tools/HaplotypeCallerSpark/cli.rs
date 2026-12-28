//! Standalone local HaplotypeCallerSpark. ReadsPipelineSpark bypasses this
//! driver, since its input has already been sorted, recalibrated and filtered.
#![allow(non_snake_case)]
use super::HaplotypeCallerSparkInput;
use super::{caller_arguments::{self, decimal, integer, HaplotypeCallerArgumentCollection}, HaplotypeCallerSpark};
use crate::{
    assembly_region_walker_spark::AssemblyRegionWalkerSpark,
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    haplotype_caller_engine_native::{makeStandardHCReadFilters, DEFAULT_READ_QUALITY_FILTER_THRESHOLD},
    haplotype_caller_native::native_features::CallerOverlaps,
    read_walker_native::{self, library, sam::withSparkReadFilters},
    reads_spark_sink,
    reads_spark_source::ReadsSparkSource,
    spark_command_line_program::SparkCommandLineProgram,
    spark_sharder::{AssemblyLayout, OrderedAssemblyShards},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMSequenceDictionary, SortOrder},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::path::{Path, PathBuf};

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("strict", "", true, false),
    Spec::new("read-shard-size", "read-shard-size", false, false),
    Spec::new("read-shard-padding", "read-shard-padding", false, false),
    Spec::new("min-assembly-region-size", "", false, false),
    Spec::new("max-assembly-region-size", "", false, false),
    Spec::new("assembly-region-padding", "", false, false),
    Spec::new("max-reads-per-alignment-start", "", false, false),
    Spec::new("active-probability-threshold", "", false, false),
    Spec::new("max-prob-propagation-distance", "", false, false),
    Spec::new("force-active", "", true, false),
    Spec::new("padding-around-indels", "", false, false),
    Spec::new("padding-around-snps", "", false, false),
    Spec::new("padding-around-strs", "", false, false),
    Spec::new("enable-legacy-assembly-region-trimming", "", true, false),
    Spec::new("max-extension-into-assembly-region-padding-legacy", "", false, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("disable-tool-default-annotations", "", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new("program-name", "", false, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    Spec::new("bam-partition-size", "", false, false),
    Spec::new("use-nio", "", true, false),
];

fn walkerArguments(args: &ParsedArguments) -> HtsResult<AssemblyRegionWalkerSpark> {
    let mut walker = AssemblyRegionWalkerSpark::default();
    walker.strict = args.get("strict") == Some("true");
    walker.shuffle = args.get("shuffle") == Some("true");
    let sh = &mut walker.shardingArgs;
    let ar = &mut walker.assemblyRegionArgs;
    sh.readShardSize = integer(args, "read-shard-size", sh.readShardSize)?;
    sh.readShardPadding = integer(args, "read-shard-padding", sh.readShardPadding)?;
    ar.minAssemblyRegionSize = integer(args, "min-assembly-region-size", ar.minAssemblyRegionSize)?;
    ar.maxAssemblyRegionSize = integer(args, "max-assembly-region-size", ar.maxAssemblyRegionSize)?;
    ar.assemblyRegionPadding = integer(args, "assembly-region-padding", ar.assemblyRegionPadding)?;
    ar.maxReadsPerAlignmentStart = integer(args, "max-reads-per-alignment-start", ar.maxReadsPerAlignmentStart)?;
    ar.activeProbThreshold = decimal(args, "active-probability-threshold", ar.activeProbThreshold)?;
    ar.maxProbPropagationDistance = integer(args, "max-prob-propagation-distance", ar.maxProbPropagationDistance)?;
    ar.forceActive = args.get("force-active") == Some("true");
    ar.indelPaddingForGenotyping = integer(args, "padding-around-indels", ar.indelPaddingForGenotyping)?;
    ar.snpPaddingForGenotyping = integer(args, "padding-around-snps", ar.snpPaddingForGenotyping)?;
    ar.strPaddingForGenotyping = integer(args, "padding-around-strs", ar.strPaddingForGenotyping)?;
    ar.enableLegacyAssemblyRegionTrimming = args.get("enable-legacy-assembly-region-trimming") == Some("true");
    ar.maxExtensionIntoRegionPadding = integer(args, "max-extension-into-assembly-region-padding-legacy", ar.maxExtensionIntoRegionPadding)?;
    Ok(walker)
}


/// The driver parses options before Spark starts but opens the sample
/// file only when HC initializes its genotyping engines.
pub(crate) struct Contamination {
    pub(super) fraction: f64,
    pub(super) file: Option<PathBuf>,
}

impl Contamination {
    pub(crate) fn parse(args: &ParsedArguments) -> HtsResult<Option<Self>> {
        let fraction = decimal(args, "contamination-fraction-to-filter", 0.0)?;
        let file = args.get("contamination-fraction-per-sample-file")
            .filter(|s| *s != "null")
            .map(rupicard_jdk::java::io::file::file_name)
            .map(PathBuf::from);
        Ok((fraction > 0.0 || file.is_some()).then_some(Self { fraction, file }))
    }

    fn validatePartitioning(&self, path: &Path, parts: usize, shuffle: bool) -> HtsResult<()> {
        // A fraction >= 1 removes whole groups without drawing. A sample
        // file may override that default with a partial draw. Utils shares
        // WELL across local Spark tasks, unlike a per-partition caller.
        if (self.file.is_some() || self.fraction < 1.0)
            && (parts != 1 || shuffle || !path.extension().is_some_and(|s| s.eq_ignore_ascii_case("bam")))
        {
            return Err(Failure(69,
                "Spark HC contamination sampling requires a single BAM partition without shuffle".into(),
            ));
        }
        Ok(())
    }
}

/// Both drivers expose HC and assembly-region options. Only
/// HaplotypeCallerSpark inherits the walker's --shuffle switch.
pub(crate) struct CallerSettings {
    pub walker: AssemblyRegionWalkerSpark,
    pub hcArgs: HaplotypeCallerArgumentCollection,
    pub mode: &'static str,
}

impl CallerSettings {
    pub(crate) fn addArguments(specs: &mut Vec<Spec<'static>>) {
        specs.extend_from_slice(ARGUMENTS);
        specs.extend_from_slice(caller_arguments::ARGUMENTS);
        specs.extend(caller_arguments::SMITH_WATERMAN_ARGUMENTS.into_iter().flatten()
            .map(|key| Spec::new(key, "", false, false)));
        specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
        specs.extend(reads_spark_sink::ARGUMENTS);
        for mut spec in read_walker_native::ARGS.iter().copied() {
            match spec.name {
                "reference" | "output" => spec.required = true,
                "disable-bam-index-caching" | "add-output-sam-program-record" => continue,
                _ => (),
            }
            specs.push(spec);
        }
        specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    }

    pub(crate) fn new(args: &ParsedArguments) -> HtsResult<Self> {
        let walker = walkerArguments(args)?;
        let hcArgs = HaplotypeCallerArgumentCollection::new(args)?;
        let mode = match args.get("emit-ref-confidence").unwrap_or("NONE") {
            "NONE" => "NONE",
            "GVCF" => "GVCF",
            // A null enum enables reference confidence (!= NONE) but does
            // not select the GVCF block combiner (== GVCF).
            "BP_RESOLUTION" | "null" => "BP_RESOLUTION",
            mode => return Err(Failure(1, format!(
                "Argument emit-ref-confidence has a bad value: {mode}. '{mode}' is not a valid value for ReferenceConfidenceMode. Allowed values are Possible values: {{NONE, BP_RESOLUTION, GVCF}} "
            ))),
        };
        Ok(Self { walker, hcArgs, mode })
    }
}

impl HaplotypeCallerSpark<'_> {
    pub fn run(argv: &[String]) -> HtsResult<()> {
        let mut specs = vec![Spec::new("shuffle", "shuffle", true, false)];
        specs.extend_from_slice(caller_arguments::CONTAMINATION_ARGUMENTS);
        CallerSettings::addArguments(&mut specs);
        #[cfg(feature = "htsjdk-libdeflate")]
        specs.push(reads_spark_sink::USE_JDK_DEFLATER);
        // Each Spark entry point defers its own required arguments until
        // after descriptor resolution.
        for spec in &mut specs {
            if matches!(spec.name, "output" | "reference" | "input") {
                spec.required = false;
            } else if matches!(spec.name, "dbsnp" | "comparison" | "read-index") {
                spec.taggable = true;
            }
        }
        let args = CommandLineArgumentParser::new(&specs).parseArguments(argv)
            .map_err(|e| Failure(1, e.message))?;
        // This parser registers untagged inputs. A raw null clears a required
        // collection during binding. A literal line in a .list is a path.
        if args.occurrences().any(|item| item == ("input", Some("null"))) {
            return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
        }
        let contamination = Contamination::parse(&args)?;
        let settings = CallerSettings::new(&args)?;
        let split = bamPartitionSplitSize(&args)?;
        let (filters, annotations) = withSparkReadFilters(
            &args, makeStandardHCReadFilters(), DEFAULT_READ_QUALITY_FILTER_THRESHOLD, || {
                let annotations = Self::makeVariantAnnotations(&args, settings.mode != "NONE")?;
                // GATKSparkTool declares its reference before its reads.
                for name in ["output", "reference", "input"] {
                    if args.get(name).is_none() {
                        return Err(Failure(1, format!(
                            "Argument {name} was missing: Argument '{name}' is required"
                        )));
                    }
                }
                Ok(annotations)
            },
        )?;
        // Even though this tool writes VCF, the inherited Spark read
        // options are bound and validated before opening inputs.
        reads_spark_sink::validateArguments(&args)?;
        crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
        let program = SparkCommandLineProgram::new("HaplotypeCallerSpark", &args);
        program.doWorkWithProperties(&args, reads_spark_sink::takeUMask, |ctx, mask| {
            // An explicit null satisfies the required scalar argument but
            // leaves the reference absent. Intervals then use the BAM header.
            let reference = args.get("reference").filter(|raw| *raw != "null")
                .map(HtsPath::new).transpose().map_err(user)?;
            let initialized = reference.as_ref()
                .map(GATKSparkTool::initializeReference).transpose()?;
            let (file, dictionary) = match &initialized {
                Some((file, dictionary)) => (Some(*file), Some(dictionary)),
                None => {
                    // ReadsSparkSource.getHeader checks CRAM before the
                    // missing-file, feature, interval and output checks.
                    if let [input] = args.values("input") {
                        if HtsPath::new(input).map_err(user)?.isCram() {
                            return Err(user("A reference is required for CRAM input"));
                        }
                    }
                    (None, None)
                }
            };
            // FeatureManager skips an untagged null scalar and an empty
            // comparison collection, even if Barclay retained the option name.
            let unsupportedFeature = if args.get("dbsnp").is_some_and(|raw| raw != "null"
                || args.tags("dbsnp").first().is_some_and(Option::is_some))
            {
                Some("HaplotypeCallerSpark does not yet support -D or --dbsnp arguments")
            } else if !args.values("comparison").is_empty() {
                Some("HaplotypeCallerSpark does not yet support -comp or --comp arguments")
            } else {
                None
            };
            let source = GATKSparkTool::initializeReadsWithFeatures(
                &args, filters, ctx.workers, ctx.javaSerializer, split, file, dictionary,
                || {
                    settings.hcArgs.validatePloidyInput()?;
                    if unsupportedFeature.is_some() {
                        // Spark rejects these tracks in runTool, but their
                        // headers and indexes must still open first. Never
                        // query records or check overlap-name conflicts.
                        CallerOverlaps::open(&args, None)?.close()?;
                    }
                    Ok(())
                },
            )?;
            Self::runTool(
                &args, source, settings, initialized, split, mask, annotations, contamination,
                unsupportedFeature,
            )
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn runTool(
        args: &ParsedArguments, initial: GATKSparkTool, settings: CallerSettings,
        initialized: Option<(&Path, SAMSequenceDictionary)>, split: i32, mask: Option<&str>,
        annotations: Vec<&'static str>, contamination: Option<Contamination>,
        unsupportedFeature: Option<&'static str>,
    ) -> HtsResult<()> {
        let CallerSettings { mut walker, hcArgs, mode } = settings;
        // AssemblyRegionWalkerSpark retains unpadded shard coordinates for
        // calling. Only the input query is widened by read-shard-padding.
        let mut source = initial.reads.ok_or("Missing reads")?;
        let header = source.sharedHeader();
        let intervalDictionary = match &initialized {
            Some((_, dictionary)) => dictionary,
            None => header.getSequenceDictionary(),
        };
        let padded = walker.editIntervals(initial.intervals.as_deref(), intervalDictionary)?;
        let output = args.get("output").ok_or("Missing output")?;
        if output == "null" {
            // Explicit null satisfies a required String scalar. Its first
            // dereference is the output.endsWith check in runTool.
            return Err(Failure(3, "java.lang.NullPointerException: Cannot invoke \"String.endsWith(String)\" because \"this.output\" is null".into()));
        }
        Self::rejectBCF(output)?;
        if let Some(message) = unsupportedFeature.or_else(|| {
            args.get("bam-output").filter(|raw| *raw != "null")
                .map(|_| "HaplotypeCallerSpark does not yet support -bamout or --bamOutput")
        }) {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: {message}")));
        }
        if header.getSortOrder() != SortOrder::coordinate {
            return Err(Failure(3, "java.lang.IllegalStateException: The reads must be coordinate sorted.".into()));
        }
        let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        if !source.hasIndex() {
            let uri = input.getURI().replacen("file:///", "file:/", 1);
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
        }
        // AssemblyRegionWalkerSpark.editIntervals supplies a traversal even
        // without -L. Disq broadcasts those bounds before the first read.
        if initial.javaSerializer {
            let path = args.get("input").ok_or("Missing reads")?;
            return Err(user(format!(
                "Failed to load reads from {path}\n Caused by:org.disq_bio.disq.HtsjdkReadsTraversalParameters"
            )));
        }
        // addReferenceFilesForSpark accepts a null path. The first strict
        // dereference is IOUtils.getPath in assemblyRegionEvaluatorSupplierBroadcast.
        let (file, dictionary) = initialized.ok_or_else(|| {
            Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
        })?;
        let path = input.toPath().map_err(user)?;
        let length = path.metadata().map_err(user)?.len();
        let (bytes, parts) = ReadsSparkSource::bamPartitionLayout(
            length, split, args.get("use-nio") == Some("true"),
        );
        if let Some(options) = &contamination {
            options.validatePartitioning(path, parts, walker.shuffle)?;
        }
        // getReads validates the traversal bounds before the evaluator
        // broadcast opens its reference, but the RDD is still lazy.
        let reference = file.to_str().ok_or("Invalid reference path")?;
        let calling = super::TaskReference::initial(reference)?;
        let mut reads = Vec::new();
        let layout = if parts == 1 {
            source.forEachOwnedRead(
                initial.filters, Some(&padded), initial.unmapped,
                |read| { reads.push(read); Ok(()) },
            )?;
            AssemblyLayout::default()
        } else {
            if walker.shuffle || initial.unmapped
                || source.fixPartitionsIfQueryGrouped().is_some()
                || !path.extension().is_some_and(|s| s.eq_ignore_ascii_case("bam"))
            {
                return Err(Failure(69, "Unsupported HaplotypeCallerSpark BAM split mode".into()));
            }
            let mut plan = OrderedAssemblyShards::new(
                &dictionary, walker.intervalShards(), bytes, parts, walker.shardingArgs.readShardSize,
                walker.assemblyRegionArgs.maxReadsPerAlignmentStart, initial.intervals.is_some(),
            )?;
            source.includeFileSource()?;
            source.forEachOwnedRead(initial.filters, Some(&padded), false, |mut read| {
                plan.accept(&mut read, &reads)?;
                reads.push(read);
                Ok(())
            })?;
            plan.finish(reads.len(), walker.strict.then(|| header.getSequenceDictionary()))?
        };
        let batch = HaplotypeCallerSparkInput {
            filteredReadsForHC: reads,
            readsHeader: header,
            sequenceDictionary: dictionary,
            reference: reference.to_owned(),
            intervalShards: walker.takeIntervalShards(),
            shardingArgs: walker.shardingArgs,
            assemblyRegionArgs: walker.assemblyRegionArgs,
            output: output.to_owned(),
            annotations, hcArgs,
            strict: walker.strict,
            overlapHeaders: None,
            populationPriors: None,
            outputPermissions: None,
            createOutputVariantIndex: args.get("create-output-variant-index") != Some("false"),
            emitReferenceConfidence: mode.to_owned(),
        };
        // This entry point unwraps user exceptions raised inside a Spark
        // job. ReadsPipelineSpark calls the static HC method without that catch.
        HaplotypeCallerSpark::withArguments(&batch, true, walker.shuffle, parts, contamination)?
            .processAssemblyRegions(mask, layout, calling, args.get("use-jdk-deflater") == Some("true"))
    }
}
