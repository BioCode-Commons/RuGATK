//! Compare paired actual/expected GVCF or multi-sample local VCF drivers.
#![allow(non_snake_case)]
use crate::{
    allele_subsetting_utils::native::subsetAlleles,
    command_line_program_native::{infoEnabled, warnEnabled},
    failure::{Failure, HtsResult},
    flow_based_argument_collection_native::{doubleArg as argsDouble, integerArg as argsInt},
    gatk_path::GATKPath,
    gatk_variant_context_utils_native::{isAlleleInList, reverseTrimAlleles},
    genotype_assignment_method::GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
    interval_filtering_vcf_writer_native::Mode,
    logging_utils::{parseVerbosity, LoggingUtils},
    main_program::ToolUsage,
    multi_variant_input_argument_collection::DrivingVariantPaths,
    multi_variant_walker_native::MultiVariantWalker,
    multi_variant_walker_grouped_by_overlap::{MultiVariantWalkerGroupedByOverlap, NamedVariant},
    progress_meter::ProgressMeter,
    queryname_sam::exception,
    read_input_argument_collection::BoundReadPaths,
    read_walker_native::{
        filter_options::native::{checkResolvedInstances, validateWalkerPlugins},
        library, sam::ReadToolOptions, ReadsPathDataSource,
    },
    required_interval_argument_collection::ReadIntervalOptions,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal},
};
use ruhtsjdk::htsjdk::{
    io::IOPath,
    variant::variantcontext::{
        Allele, Genotype, VariantAttribute as Value, VariantContext, VariantContextBuilder,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{
    ffi::OsStr,
    fmt::Display,
    io::{BufWriter, Write},
    process::ExitCode,
    sync::Arc,
};

#[path = "VCFComparator/attributes.rs"]
mod attributes;
#[path = "VCFComparator/genotypes.rs"]
mod genotypes;
#[path = "ReblockGVCF/subset.rs"]
mod reblock;

const OPTIONS: &[Spec<'static>] = &[
    // Retain explicit Boolean operands across argument-file expansion for
    // OptionSet.valueOf. The help handler rejects multiple values.
    Spec::new("help", "h", true, true),
    // Required arguments are checked after value conversion and plugin resolution.
    Spec::new("variant", "V", false, true).taggable(),
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
    Spec::new("input", "I", false, true).taggable(),
    crate::read_input_argument_collection::READ_INDEX.taggable(),
    // GATKTool accepts the writer options even for a tool that only writes
    // plain-text warnings. No SAM or variant writer is created here.
    Spec::new("lenient", "LE", true, false),
    Spec::new("create-output-bam-index", "OBI", true, false),
    Spec::new("create-output-bam-md5", "OBM", true, false),
    // Barclay retains identical short and long names in diagnostics,
    // although the generated help prints the name just once.
    Spec::new("add-output-sam-program-record", "add-output-sam-program-record", true, false),
    Spec::new("add-output-vcf-command-line", "add-output-vcf-command-line", true, false),
    Spec::new("disable-sequence-dictionary-validation", "disable-sequence-dictionary-validation", true, false),
    Spec::new("disable-tool-default-read-filters", "disable-tool-default-read-filters", true, false),
    Spec::new("output-cram-version", "", false, false),
    Spec::new("max-variants-per-shard", "", false, false),
    Spec::new("variant-output-filtering", "", false, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    crate::read_input_argument_collection::READ_VALIDATION_STRINGENCY,
    Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
    Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
    Spec::new("cloud-prefetch-buffer", "CPB", false, false),
    Spec::new("gcs-max-retries", "gcs-retries", false, false),
    Spec::new("gcs-project-for-requester-pays", "", false, false),
    Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("ignore-variants-starting-outside-interval", "", true, false),
    Spec::new("ignore-reference-blocks", "ignore-ref-blocks", true, false),
    Spec::new("combine-variants-distance", "", false, false),
    Spec::new("max-distance", "", false, false),
    Spec::new("ref-padding", "", false, false),
    Spec::new("warn-on-errors", "warn-on-errors", true, false),
    Spec::new("finish-before-failing", "", true, false),
    Spec::new("ignore-quals", "", true, false),
    Spec::new("ignore-non-ref-data", "", true, false),
    Spec::new("ignore-annotations", "", true, false),
    Spec::new("ignore-genotype-annotations", "", true, false),
    Spec::new("ignore-genotype-phasing", "", true, false),
    Spec::new("ignore-filters", "", true, false),
    Spec::new("positions-only", "", true, false),
    Spec::new("allow-new-stars", "", true, false),
    Spec::new("allow-extra-alleles", "", true, false),
    Spec::new("allow-missing-stars", "", true, false),
    Spec::new("ignore-star-attributes", "", true, false),
    Spec::new("allow-nan-mismatch", "", true, false),
    Spec::new("mute-acceptable-diffs", "", true, false),
    Spec::new("ignore-hom-ref-attributes", "", true, false),
    Spec::new("ignore-dbsnp-ids", "", true, false),
    Spec::new("ignore-gq0", "", true, false),
    Spec::new("ignore-some-multi-allelics", "", true, false),
    Spec::new("default-ploidy", "", false, false),
    Spec::new("qual-change-allowed", "", false, false),
    Spec::new("inbreeding-coeff-change-allowed", "", false, false),
    Spec::new("good-qual-threshold", "", false, false),
    Spec::new("dp-change-allowed", "", false, false),
    Spec::new("ranksum-change-allowed", "", false, false),
    Spec::new("likelihood-change-allowed", "", false, false),
    Spec::new("output-warnings", "", false, false).taggable(),
    Spec::new("ignore-attribute", "", false, true),
    Spec::new("annotations-to-keep", "", false, true),
];

struct VCFComparator<'a> {
    isSingleSample: bool,
    alleleNumberIsDifferent: bool,
    inbreedingCoeffIsDifferent: bool,
    failOnCompletion: bool,
    outputStream: Option<BufWriter<Box<dyn Write + Send>>>,
    ignoreAttributes: &'a [String],
    annotationsToKeep: &'a [String],
    warnOnError: bool,
    finishBeforeFailing: bool,
    ignoreQuals: bool,
    ignoreNonRefData: bool,
    ignoreAnnotations: bool,
    ignoreGenotypeAnnotations: bool,
    ignoreGenotypePhasing: bool,
    ignoreFilters: bool,
    positionsOnly: bool,
    allowNewStars: bool,
    allowExtraAlleles: bool,
    allowMissingStars: bool,
    ignoreStarAttributes: bool,
    allowNanMismatch: bool,
    muteDiffs: bool,
    ignoreHomRefAttributes: bool,
    ignoreDbsnp: bool,
    ignoreGq0: bool,
    ignoreSomeMultiAllelics: bool,
    defaultPloidy: i32,
    qualTolerance: f64,
    inbreedingCoeffTolerance: f64,
    goodQualThreshold: f64,
    dpChange: i32,
    ranksumTolerance: f64,
    likelihoodTolerance: i32,
}

// Barclay only lists active conditional arguments after resolving defaults.
// Of the two default annotation groups only RMSMappingQuality has options.
fn printResolvedUsage(args: &ParsedArguments<'_>) {
    const ANNOTATIONS: &str = "Conditional Arguments for annotation:\n\n";
    const RMS: &str = "Valid only if \"RMSMappingQuality\" is specified:";
    const FILTERS: &str = "Conditional Arguments for readFilter:\n\n";
    const OWNER: &str = "Valid only if \"";
    let usage = ToolUsage::VCFComparator.text();
    if let Some((common, rest)) = usage.split_once(ANNOTATIONS) {
        if let Some((_, tail)) = rest.split_once(RMS) {
            if let Some((rms, groups)) = tail.split_once(FILTERS) {
                let mut text = format!("{common}{ANNOTATIONS}{RMS}{rms}");
                let mut heading = FILTERS;
                for group in groups.split(OWNER).skip(1) {
                    let Some((name, _)) = group.split_once('"') else { continue };
                    if args.values("read-filter").iter().chain(args.values("inverted-read-filter"))
                        .any(|active| active == name)
                    {
                        text.push_str(heading);
                        heading = "";
                        text.push_str(OWNER);
                        text.push_str(group);
                    }
                }
                eprintln!("{text}");
                return;
            }
        }
    }
    ToolUsage::VCFComparator.print_parse_error_usage();
}

fn validateArguments(args: &ParsedArguments<'_>) -> HtsResult<()> {
    // Barclay visits the concrete class before inherited input collections
    // and makes mutex declarations symmetric before validating each field.
    if args.has("positions-only") {
        for key in [
            "ignore-quals",
            "dp-change-allowed",
            "ignore-annotations",
            "ignore-genotype-annotations",
            "ignore-filters",
            "ignore-attribute",
        ] {
            if args.has(key) {
                return Err(Failure(1,format!("Argument '{key}' cannot be used in conjunction with argument(s) positions-only")));
            }
        }
        // These two options are declared after positions-only. The parser
        // reports both names in declaration order if both were supplied.
        let conflicts = match (args.has("allow-new-stars"), args.has("allow-extra-alleles")) {
            (true, true) => Some("allow-new-stars allow-extra-alleles"),
            (true, false) => Some("allow-new-stars"),
            (false, true) => Some("allow-extra-alleles"),
            (false, false) => None,
        };
        if let Some(keys) = conflicts {
            return Err(Failure(1, format!(
                "Argument 'positions-only' cannot be used in conjunction with argument(s) {keys}"
            )));
        }
    }
    if args.has("allow-new-stars") && args.has("allow-extra-alleles") {
        return Err(Failure(1,"Argument 'allow-new-stars' cannot be used in conjunction with argument(s) allow-extra-alleles".into()));
    }
    for key in ["variant", "reference"] {
        if args.values(key).is_empty() {
            return Err(Failure(1, format!("Argument {key} was missing: Argument '{key}' is required")));
        }
    }
    Ok(())
}

fn parseValues<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<(VCFComparator<'a>, i32)> {
    argsInt(args, "combine-variants-distance", 10000)?;
    argsInt(args, "max-distance", i32::MAX)?;
    let padding = argsInt(args, "ref-padding", 1)?;
    let tool = VCFComparator {
        isSingleSample: true,
        alleleNumberIsDifferent: false,
        inbreedingCoeffIsDifferent: false,
        failOnCompletion: false,
        outputStream: None,
        annotationsToKeep: args.values("annotations-to-keep"),
        ignoreAttributes: args.values("ignore-attribute"),
        warnOnError: enabled(args, "warn-on-errors", false),
        finishBeforeFailing: enabled(args, "finish-before-failing", false),
        ignoreQuals: enabled(args, "ignore-quals", false),
        ignoreNonRefData: enabled(args, "ignore-non-ref-data", false),
        ignoreAnnotations: enabled(args, "ignore-annotations", false),
        ignoreGenotypeAnnotations: enabled(args, "ignore-genotype-annotations", false),
        ignoreGenotypePhasing: enabled(args, "ignore-genotype-phasing", false),
        ignoreFilters: enabled(args, "ignore-filters", false),
        positionsOnly: enabled(args, "positions-only", false),
        allowNewStars: enabled(args, "allow-new-stars", false),
        allowExtraAlleles: enabled(args, "allow-extra-alleles", false),
        allowMissingStars: enabled(args, "allow-missing-stars", false),
        ignoreStarAttributes: enabled(args, "ignore-star-attributes", false),
        allowNanMismatch: enabled(args, "allow-nan-mismatch", false),
        muteDiffs: enabled(args, "mute-acceptable-diffs", false),
        ignoreHomRefAttributes: enabled(args, "ignore-hom-ref-attributes", false),
        ignoreDbsnp: enabled(args, "ignore-dbsnp-ids", false),
        ignoreGq0: enabled(args, "ignore-gq0", false),
        ignoreSomeMultiAllelics: enabled(args, "ignore-some-multi-allelics", false),
        defaultPloidy: argsInt(args, "default-ploidy", 2)?,
        qualTolerance: argsDouble(args, "qual-change-allowed", 0.001)?,
        inbreedingCoeffTolerance: argsDouble(args, "inbreeding-coeff-change-allowed", 0.001)?,
        goodQualThreshold: argsDouble(args, "good-qual-threshold", 100.0)?,
        dpChange: argsInt(args, "dp-change-allowed", 0)?,
        ranksumTolerance: argsDouble(args, "ranksum-change-allowed", 0.0)?,
        likelihoodTolerance: argsInt(args, "likelihood-change-allowed", 0)?,
    };
    Ok((tool, padding))
}

struct BoundArguments<'a> {
    tool: VCFComparator<'a>,
    padding: i32,
    paths: DrivingVariantPaths<'a>,
    readPaths: BoundReadPaths<'a>,
    reference: Option<GATKPath<'a>>,
    tmpDir: Option<GATKPath<'a>>,
    master: Option<GATKPath<'a>>,
    warningsOutput: Option<GATKPath<'a>>,
    intervals: ReadIntervalOptions,
    mode: Mode,
    retries: i32,
    seconds: f64,
}

fn bind<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<BoundArguments<'a>> {
    let max = argsInt(args, "max-variants-per-shard", 0)?;
    if max < 0 {
        return Err(Failure(1, format!(
            "Argument max-variants-per-shard has a bad value: {max}. minimum allowed value 0"
        )));
    }
    if args.has("read-validation-stringency") {
        crate::read_input_argument_collection::ReadInputArguments::new(args)?;
    }
    let mode = match args.get("variant-output-filtering") {
        None | Some("null") => Mode::Anywhere,
        Some(raw) => Mode::from_argument(raw)?,
    };
    let (retries, seconds) = ReadToolOptions::parse_numeric(args)?;
    // withParsedArguments has loaded the raw command-line configuration
    // before expanding argument files. Explicit options override its defaults.
    let retries = if args.has("gcs-max-retries") {
        retries
    } else {
        crate::config_factory_native::getGATKConfig()
            .map_or(retries, |config| config.gcsMaxRetries())
    };
    let intervals = ReadIntervalOptions::bind(args)?;
    let (tool, padding) = parseValues(args)?;
    // Barclay binds these path arguments in OptionSet order, independent
    // of the command-line order. Do not resolve or open the paths yet.
    let reference = GATKPath::fromArguments(args, "reference")?;
    let tmpDir = GATKPath::fromArguments(args, "tmp-dir")?;
    let readPaths = BoundReadPaths::bindIndicesFirst(args)?;
    crate::gatk_path::validateClearedPaths(args, "variant", Some("V/variant"))?;
    let paths = DrivingVariantPaths::bind(args)?;
    Ok(BoundArguments {
        tool,
        padding,
        paths,
        readPaths,
        reference,
        tmpDir,
        master: GATKPath::fromArguments(args, "sequence-dictionary")?,
        warningsOutput: GATKPath::fromArguments(args, "output-warnings")?,
        intervals,
        mode,
        retries,
        seconds,
    })
}

fn resolveFilters(args: &ParsedArguments<'_>) -> HtsResult<bool> {
    if !["read-filter", "inverted-read-filter", "disable-read-filter", "disable-tool-default-read-filters",
         "minimum-mapping-quality", "maximum-mapping-quality"].iter().any(|name| args.has(name))
        && !library::ARGUMENTS.iter().any(|(spec, _)| args.has(spec.name))
    {
        return Ok(false);
    }
    // Stringency and interval options were converted by bind(). Keep
    // plugin resolution before validation of required input arguments.
    library::bind_header_arguments(args)?;
    validateWalkerPlugins(args, &["WellformedReadFilter"], true)?;
    Ok(true)
}

fn execute(
    args: &ParsedArguments<'_>,
    bound: BoundArguments<'_>,
    filters: bool,
) -> HtsResult<()> {
    let BoundArguments {
        mut tool, padding, paths, readPaths, reference, master, warningsOutput, intervals, mode, retries, seconds, ..
    } = bound;
    // BucketUtils checks the retry count when setting the provider defaults,
    // even if every path in the command turns out to be local.
    if retries < 0 {
        return Err(exception("java.lang.IllegalArgumentException", "maxRetries must be >= 0"));
    }
    if warnEnabled() {
        crate::tool_status::warnOnToolStatus("VCFComparator", crate::tool_status::ToolStatus::Experimental);
    }
    let master = master.as_ref().map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
    // A required scalar must have been supplied, but untagged "null"
    // supplies no reference. A tagged "null" still names a real path.
    let referencePath = reference.as_ref().map(|path| {
        path.asHtsPath().toPath().map_err(crate::gatk_path::inputPathFailure)
    }).transpose()?;
    let context = referencePath.map(crate::reference_context_native::ReferenceContext::new).transpose()?;
    // initializeReads opens the headers after the reference and before
    // features. The comparator never queries the supplied ReadsContexts.
    let mut reads = (!readPaths.sources.is_empty()).then(|| {
        ReadsPathDataSource::openBound(args, referencePath, true, readPaths)
    }).transpose()?;
    let inputs = context.as_ref().map(|c| c.getSequenceDictionary()).transpose().and_then(|dictionary| {
        MultiVariantWalker::newWithReference(
            args, paths, master.as_ref(), dictionary,
            reads.as_ref().map(|source| (source.getHeader().getSequenceDictionary(), source.has_cram)),
            false, intervals,
        )
    });
    let closed = context.map_or(Ok(()), |c| c.close());
    let mut inputs = inputs.inspect_err(|_| {
        if let Some(source) = &mut reads {
            let _ = source.close();
        }
    })?;
    closed?;
    // GATKTool checks this after dictionary validation and before
    // onTraversalStart. An explicit unbounded mode has no such requirement.
    if mode != Mode::Anywhere && args.values("intervals").is_empty()
        && args.values("exclude-intervals").is_empty()
    {
        printResolvedUsage(args);
        let _ = inputs.close();
        if let Some(source) = &mut reads {
            let _ = source.close();
        }
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    let result = ProgressMeter::with_disabled(seconds, !infoEnabled()).and_then(|mut meter| {
        meter.setRecordLabel("variants")?;
        tool.onTraversalStart(&inputs, warningsOutput.as_ref())?;
        meter.start()?;
        let grouped = MultiVariantWalkerGroupedByOverlap::beforeTraverse(
            args, &inputs, padding, reference.is_some(),
        )?;
        // GATKTool.makeReadFilter only supplies headers when reads exist.
        // The comparator does not ask the contexts for any read records.
        if reads.is_some() && filters {
            checkResolvedInstances(args)?;
            library::initialize_header_arguments(args)?;
        }
        grouped.traverse(&mut inputs, &mut meter, |group| tool.apply(group))?;
        meter.stop()?;
        tool.onTraversalSuccess()
    });
    result.and(tool.closeTool()).and(inputs.close())
        .and(reads.as_mut().map_or(Ok(()), ReadsPathDataSource::close))
}
pub(crate) fn argumentSpecs() -> Vec<Spec<'static>> {
    let mut options = OPTIONS.to_vec();
    options.extend(crate::variant_walker_base_native::OPTIONS.iter()
        .filter(|opt| !OPTIONS.iter().any(|s| s.name == opt.name)).copied());
    options.extend(crate::read_walker_native::ARGS.iter().filter(|s| matches!(
        s.name, "read-filter" | "inverted-read-filter" | "disable-read-filter" |
            "minimum-mapping-quality" | "maximum-mapping-quality"
    )).copied());
    options.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    options
}
pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let options = argumentSpecs();
    let usage = ToolUsage::VCFComparator;
    crate::variant_walker::native::report(crate::queryname_sam::withParsedArguments(
        args, &options, Some(usage), |parsed| {
            for warning in &parsed.warnings {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
            // Barclay converts arguments and checks constraints before
            // CommandLineProgram resolves the temporary directory.
            let bound = bind(parsed).inspect_err(|_| usage.print_parse_error_usage())?;
            let level = match parsed.get("verbosity") {
                Some("null") => None,
                value => Some(parseVerbosity(value.unwrap_or("INFO"))
                    .inspect_err(|_| usage.print_parse_error_usage())?),
            };
            let filters = resolveFilters(parsed).inspect_err(|_| usage.print_parse_error_usage())?;
            validateArguments(parsed).inspect_err(|_| printResolvedUsage(parsed))?;
            if filters {
                library::check_header_arguments(parsed)
                    .inspect_err(|e| if e.0 == 1 { printResolvedUsage(parsed); })?;
            }
            if ["annotation", "annotations-to-exclude", "annotation-group"].iter()
                .any(|key| !parsed.values(key).is_empty())
            {
                return Err(Failure(69, "VCFComparator currently supports only the default annotation groups.".into()));
            }
            let level = level.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            LoggingUtils::setLoggingLevel(level, || {
                let temp = crate::command_line_program_native::checkedBoundTempPath(
                    bound.tmpDir.as_ref().map(GATKPath::asHtsPath), None,
                )?;
                crate::queryname_sam::withCheckedTempPath(
                    parsed, crate::gkl_bgzf::Level::Launcher, temp.as_deref(), |_| execute(parsed, bound, filters),
                )
            })
        },
    ))
}

fn genotypes(vc: &VariantContext) -> HtsResult<&[Arc<Genotype>]> {
    vc.getGenotypes().getGenotypes().map_err(internal)
}
fn first(vc: &VariantContext) -> HtsResult<&Genotype> {
    vc.getGenotypes().get(0).map(Arc::as_ref).map_err(internal)
}
fn concrete(a: &Allele) -> bool {
    !a.isReference() && !a.isSymbolic() && a != &Allele::SPAN_DEL
}

fn wrapWithPosition(vc: &VariantContext, e: Failure) -> Failure {
    if e.0 != 2 {
        return e;
    }
    user(format!(
        "At position {}:{} {}",
        vc.getContig(),
        vc.getStart(),
        e.1
    ))
}
fn makeVariantExceptionFromDifference(
    key: &str,
    actual: impl Display,
    expected: impl Display,
) -> Failure {
    user(format!(
        "Variant contexts have different {key}: actual has {actual} expected has {expected}"
    ))
}
fn makeGenotypeExceptionFromDifference(
    key: &str,
    actual: impl Display,
    expected: impl Display,
) -> Failure {
    user(format!(
        "Genotypes have different {key}: actual has {actual} expected has {expected}"
    ))
}
fn list<T: Display>(values: &[T]) -> String {
    format!(
        "[{}]",
        values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    )
}

impl VCFComparator<'_> {
    fn onTraversalStart(
        &mut self,
        inputs: &MultiVariantWalker,
        warningsOutput: Option<&GATKPath<'_>>,
    ) -> HtsResult<()> {
        if inputs.drivingNames().len() != 2 {
            return Err(user("Bad input: VCFComparator expects exactly two inputs -- one actual and one expected."));
        }
        if inputs
            .drivingNames()
            .iter()
            .filter(|s| *s == "expected")
            .count()
            != 1
        {
            return Err(user(
                "Bad input: Tool requires exactly one expected input file",
            ));
        }
        self.isSingleSample = inputs.isSingleSample();
        if let Some(path) = warningsOutput {
            // Bind the path at parse time, but do not truncate the user's
            // file until the driving input names have been validated.
            let p = path.asHtsPath();
            if !p.isPath() {
                return Err(user(p.getToPathFailureReason()));
            }
            self.outputStream = Some(BufWriter::new(p.getOutputStream().map_err(|e| {
                let mut message = format!(
                    "Could not open output stream for {} (as URI {})",
                    p.getRawInputString(),
                    p.getURI()
                );
                if let Ok(q) = p.toPath() {
                    if q.parent()
                        .is_some_and(|dir| !dir.as_os_str().is_empty() && !dir.exists())
                    {
                        message.push_str(&format!(
                            "\nCaused by: java.nio.file.NoSuchFileException: {}",
                            q.display()
                        ));
                    } else if q.is_dir() {
                        message.push_str(&format!(
                            "\nCaused by: java.nio.file.FileSystemException: {}: Is a directory",
                            q.display()
                        ));
                    } else {
                        message.push_str(&format!("\nCaused by: {e}"));
                    }
                }
                exception("java.lang.RuntimeException", message)
            })?));
        }
        Ok(())
    }
    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(mut output) = self.outputStream.take() {
            output.flush().map_err(internal)?
        }
        Ok(())
    }
    fn onTraversalSuccess(&self) -> HtsResult<()> {
        if self.failOnCompletion {
            Err(user(
                "Some comparisons failed.  See stderr log for details.",
            ))
        } else {
            Ok(())
        }
    }
    fn throwOrWarn(&mut self, e: Failure) -> HtsResult<()> {
        if e.0 != 2 {
            return Err(e);
        }
        if self.muteDiffs && (self.alleleNumberIsDifferent || self.inbreedingCoeffIsDifferent) {
            return Ok(());
        }
        if !self.warnOnError && !self.finishBeforeFailing {
            return Err(e);
        }
        if let Some(out) = &mut self.outputStream {
            writeln!(out, "{}", e.1).map_err(internal)?
        }
        if warnEnabled() {
            eprintln!("WARN  VCFComparator - ***** {} *****", e.1)
        }
        self.failOnCompletion |= self.finishBeforeFailing;
        Ok(())
    }
    fn apply(&mut self, group: &[NamedVariant]) -> HtsResult<()> {
        if self.isSingleSample && !group[0].hasAllele(&Allele::NON_REF_ALLELE) {
            return Err(user("Bad input: Single-sample mode expects two GVCFs with <NON_REF> data for comparison"));
        }
        if group.len() == 1 {
            let vc = &group[0];
            if !self.muteDiffs || self.hasGoodEvidence(vc)? {
                if !self.ignoreGq0 && genotypes(vc)?.iter().any(|g| g.hasGQ() && g.getGQ() == 0) {
                    self.throwOrWarn(user(format!(
                        "Unmatched variant in {} at position {}:{}",
                        vc.source,
                        vc.getContig(),
                        vc.getStart()
                    )))?;
                } else {
                    return Ok(());
                }
            }
        }
        let mut low = None;
        for vc in group {
            if vc.source.as_ref() == "actual" {
                continue;
            }
            let mut matches = group.iter().filter(|v| v.getStart() == vc.getStart());
            let firstMatch = matches.next().unwrap();
            let Some(second) = matches.next() else {
                if isHighQuality(vc)?
                    && self.hasGoodEvidence(vc)?
                    && !genotypes(vc)?
                        .iter()
                        .any(|g| g.getAlleles().contains(&Allele::SPAN_DEL))
                {
                    self.throwOrWarn(user(format!(
                        "Apparent unmatched high quality variant in {} at {}:{}",
                        vc.source,
                        vc.getContig(),
                        vc.getStart()
                    )))?;
                    continue;
                }
                return Ok(());
            };
            if self.ignoreHomRefAttributes
                && (!isHighQuality(vc)?
                    || (self.isSingleSample && !first(vc)?.getAlleles().iter().any(concrete)))
            {
                return Ok(());
            }
            let actual = if firstMatch.source != vc.source {
                firstMatch
            } else {
                second
            };
            let overlap = group
                .iter()
                .take_while(|d| d.getStart() < vc.getStart())
                .filter(|d| d.getEnd() >= vc.getStart())
                .collect::<Vec<_>>();
            let expectedTrimmed = self.trimAlleles(vc, !overlap.is_empty())?;
            let actualTrimmed = self.trimAlleles(actual, !overlap.is_empty())?;
            let nearby = match low {
                Some(v) => v,
                None => {
                    let mut found = false;
                    for item in group {
                        if genotypes(item)?
                            .iter()
                            .any(|g| g.isNoCall() || (g.hasGQ() && g.getGQ() == 0))
                        {
                            found = true;
                            break;
                        }
                    }
                    low = Some(found);
                    found
                }
            };
            if self.isSingleSample && !(self.ignoreGq0 && nearby) {
                if let Err(e) = self.validateSingleSampleDeletions(
                    vc,
                    actual,
                    &expectedTrimmed,
                    &actualTrimmed,
                    &overlap,
                    nearby,
                ) {
                    self.throwOrWarn(e)?
                }
            }
            if self.positionsOnly {
                return Ok(());
            }
            if let Err(e) = self.checkVariantContextsAreMatching(
                &actualTrimmed,
                &expectedTrimmed,
                &overlap,
                nearby,
            ) {
                if e.0 != 2 {
                    return Err(e);
                }
                let lowQuality = genotypes(&expectedTrimmed)?.iter().any(|g| g.getGQ() < 20);
                if !self.muteDiffs
                    || !(self.alleleNumberIsDifferent
                        || self.inbreedingCoeffIsDifferent
                        || lowQuality)
                {
                    self.throwOrWarn(e)?
                }
            }
            if warnEnabled() && !self.muteDiffs {
                if self.alleleNumberIsDifferent {
                    eprintln!(
                        "WARN  VCFComparator - Observed allele number differed at position {}:{}",
                        vc.getContig(),
                        vc.getStart()
                    )
                }
                if self.inbreedingCoeffIsDifferent
                    && genotypes(&expectedTrimmed)?.iter().any(|g| g.getGQ() < 20)
                {
                    eprintln!("WARN  VCFComparator - Low quality genotype may have caused inbreeding coeff differences at position {}:{}",vc.getContig(),vc.getStart())
                }
            }
        }
        Ok(())
    }

    fn trimAlleles<'a>(
        &self,
        vc: &'a NamedVariant,
        overlaps: bool,
    ) -> HtsResult<std::borrow::Cow<'a, VariantContext>> {
        use std::borrow::Cow;
        // A canonical, single-sample hom-ref block retains both alleles, and
        // ReblockGVCF never replaces its INFO. Only borrow after decoding the
        // genotype and proving subsetting would preserve every FORMAT field.
        if !self.ignoreNonRefData
            && vc.getNAlleles() == 2
            && vc.getAlternateAlleles() == [Allele::NON_REF_ALLELE]
            && vc.getReference().length() == 1
            && vc.getGenotypes().size() == 1
            && vc.getFilters().is_empty()
            && vc
                .getAttributes()
                .keys()
                .all(|k| matches!(k.as_str(), "END" | "DP"))
        {
            let g = first(vc)?;
            if !g.isPhased()
                && g.getFilters().is_none()
                && g.getPloidy() == 2
                && g.getAlleles().iter().all(|a| a == vc.getReference())
                && (1..=99).contains(&g.getGQ())
                && g.getDP() > 0
                && g.getAD().is_none()
                && matches!(g.getPL(),Some([0,x,y]) if (*x).min(*y) == g.getGQ() && (*x).max(*y) <= 65535)
                && g.withExtendedAttributes(|a| a.keys().all(|k| k == "MIN_DP"))
            {
                return Ok(Cow::Borrowed(vc));
            }
        }
        let mut keep = Vec::with_capacity(vc.getAlleles().len());
        for g in genotypes(vc)? {
            if keep.is_empty() {
                keep.push(vc.getReference().clone())
            }
            if !g.getAlleles().iter().any(Allele::isNoCall) {
                for a in g.getAlleles() {
                    if (overlaps || concrete(a)) && !keep.contains(a) {
                        keep.push(a.clone())
                    }
                }
            }
        }
        if vc.getGenotypes().size() == 1 && !self.ignoreNonRefData {
            keep.push(Allele::NON_REF_ALLELE)
        }
        if keep.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "The collection is empty: must keep at least one allele",
            ));
        }
        if keep.iter().any(|alt| !vc.getAlleles().contains(alt)) {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "target allele list is not a permutation of the original allele list",
            ));
        }
        let gs = subsetAlleles(
            vc.getGenotypes(),
            self.defaultPloidy,
            vc.getAlleles(),
            &keep,
            BEST_MATCH_TO_ORIGINAL,
        )?;
        let mut b = VariantContextBuilder::fromVariant(vc);
        let attr = reblock::subsetAnnotationsIfNecessary(vc, &keep, &gs, self.annotationsToKeep)?;
        let homref = first(vc)?.isHomRef();
        b.alleles(keep).genotypes(gs);
        if !homref {
            if let Some(attrs) = attr {
                // Removing END while subsetting a symbolic block can trigger
                // HTSJDK's stop validation. Its diagnostic renders the codec's
                // logical source, carried separately by MultiVariantDataSource.
                b.source(vc.source.as_ref());
                b.attributes(&attrs);
            }
        }
        let output = b.makeOwned().map_err(|e| exception(e.className(), &e))?;
        if homref {
            Ok(Cow::Owned(output))
        } else {
            reverseTrimAlleles(output).map(Cow::Owned)
        }
    }

    fn hasGoodEvidence(&self, vc: &VariantContext) -> HtsResult<bool> {
        Ok(vc.getPhredScaledQual() > self.goodQualThreshold
            && f64::from(vc.getAttributeAsInt("DP", 0).map_err(internal)?)
                / f64::from(vc.getAttributeAsInt("AN", 0).map_err(internal)?)
                > 5.
            && f64::from(
                genotypes(vc)?
                    .iter()
                    .filter(|g| !g.isHomRef())
                    .fold(0i32, |a, g| a.wrapping_add(g.getGQ())),
            ) > self.goodQualThreshold)
    }

    fn checkVariantContextsAreMatching(
        &mut self,
        actual: &VariantContext,
        expected: &VariantContext,
        overlap: &[&NamedVariant],
        nearby: bool,
    ) -> HtsResult<()> {
        let wrap = |e| wrapWithPosition(expected, e);
        if actual.getContig() != expected.getContig() {
            return Err(wrap(user("contigs differ for VCs")));
        }
        if actual.getStart() != expected.getStart() {
            return Err(wrap(user("start positions differ for VCs")));
        }
        let compare = !(self.ignoreGq0 && nearby);
        if compare && actualHasNewAlleles(expected, actual)? {
            self.checkAlleles(actual, expected, overlap).map_err(wrap)?;
        }
        if !self.ignoreDbsnp
            && actual.getID() != expected.getID()
            && actual.getNAlleles() == expected.getNAlleles()
        {
            return Err(wrap(user("dbsnp IDs differ for VCs")));
        }
        if self.ignoreAnnotations {
            return Ok(());
        }
        if compare {
            if !self.ignoreQuals {
                let diff = (actual.getPhredScaledQual() - expected.getPhredScaledQual()).abs();
                if diff > self.qualTolerance {
                    return Err(wrap(user(format!(
                        "qual scores differ by {}, which is more than {}",
                        double::toString(diff),
                        double::toString(self.qualTolerance)
                    ))));
                }
            }
            self.checkAttributes(actual, expected, false)
                .map_err(wrap)?;
        }
        if !self.alleleNumberIsDifferent {
            if !self.ignoreFilters {
                if actual.filtersWereApplied() != expected.filtersWereApplied() {
                    return Err(wrap(user(" filters were not applied to both variants")));
                }
                if actual.getFilters() != expected.getFilters() {
                    let exp = if expected.getFilters().is_empty() {
                        "PASS".to_owned()
                    } else {
                        list(expected.filtersInIterationOrder())
                    };
                    return Err(wrap(user(format!(
                        "variants have different filters: expected has {exp} and actual has {}",
                        list(actual.filtersInIterationOrder())
                    ))));
                }
            }
            // The Java loop checks genotype zero on every iteration. This check
            // has no side effects, so the first success also proves subsequent ones.
            if !actual.getGenotypes().isEmpty() {
                self.checkGenotypes(first(actual)?, first(expected)?, nearby)
                    .map_err(wrap)?
            }
        }
        Ok(())
    }

    fn checkAlleles(
        &self,
        actual: &VariantContext,
        expected: &VariantContext,
        overlap: &[&NamedVariant],
    ) -> HtsResult<()> {
        let extra = actualHasNewAlleles(actual, expected)?;
        if self.ignoreGenotypePhasing && !extra {
            return Ok(());
        }
        let mismatch = |prefix: &str| {
            user(format!(
                "{prefix}Alleles are mismatched at {}:{}: actual has {} and expected has {}",
                actual.getContig(),
                actual.getStart(),
                list(actual.getAlternateAlleles()),
                list(expected.getAlternateAlleles())
            ))
        };
        if !self.allowExtraAlleles && extra {
            return Err(mismatch(""));
        }
        if !self.allowNewStars
            && actual.hasAllele(&Allele::SPAN_DEL)
            && !expected.hasAllele(&Allele::SPAN_DEL)
        {
            if !overlap.iter().any(|v| v.source.as_ref() == "actual") {
                return Err(mismatch("Actual has new unmatched * allele. "));
            }
        } else if !self.allowMissingStars
            && expected.hasAllele(&Allele::SPAN_DEL)
            && !actual.hasAllele(&Allele::SPAN_DEL)
        {
            if expected
                .getAlleles()
                .iter()
                .any(|a| a != &Allele::SPAN_DEL && !actual.hasAllele(a))
            {
                return Err(mismatch("Actual missing * allele. "));
            }
        } else {
            return Err(mismatch(""));
        }
        Ok(())
    }
}

fn actualHasNewAlleles(actual: &VariantContext, expected: &VariantContext) -> HtsResult<bool> {
    for a in actual.getAlternateAlleles() {
        if !isAlleleInList(
            actual.getReference(),
            a,
            expected.getReference(),
            expected.getAlternateAlleles(),
        )? {
            return Ok(true);
        }
    }
    Ok(false)
}
fn isHighQuality(vc: &VariantContext) -> HtsResult<bool> {
    if vc.getGenotypes().size() == 1 {
        let g = first(vc)?;
        let Some(pl) = g.getPL() else {
            return Ok(false);
        };
        return Ok(!g.isHomRef()
            && pl.first() != Some(&0)
            && !g.getAlleles().contains(&Allele::NON_REF_ALLELE)
            && vc.getPhredScaledQual() > 0.01
            && pl.iter().any(|v| *v > 0));
    }
    for g in genotypes(vc)? {
        if !g.isHomRef() && passesGnomadAdjCriteria(g)? {
            return Ok(true);
        }
    }
    Ok(false)
}
fn passesGnomadAdjCriteria(g: &Genotype) -> HtsResult<bool> {
    if !g.hasGQ() || g.getGQ() < 20 || !g.hasDP() || g.getDP() < 10 || !g.isHet() {
        return Ok(false);
    }
    let Some(ad) = g.getAD() else {
        return Ok(false);
    };
    let i = usize::from(g.isHetNonRef());
    let at = |index: usize| {
        ad.get(index).map(|n| f64::from(*n)).ok_or_else(|| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", ad.len()),
            )
        })
    };
    let numerator = at(i + 1)?;
    let ab = numerator / (at(i)? + numerator);
    Ok((0.2..=0.8).contains(&ab))
}
