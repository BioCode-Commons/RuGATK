//! DownsampleByDuplicateSet.java. One deterministic random draw per retained
//! family, using the same java.util.Random sequence as GATK 4.7.0.0.
#![allow(non_snake_case)]
use crate::{
    duplicate_set_walker::{DuplicateSetWalker, MIN_REQUIRED_READS_NAME, MIN_REQUIRED_READS_PER_STRAND_NAME},
    failure::{Failure, HtsResult},
    gatk_read_writer::GATKReadWriter,
    main_program::ToolUsage,
    queryname_sam::{
        createSAMWriterAtWithTemp, exception, getHeaderForSAMWriter, scalarGATKPath,
        withCommandLineStartup, withParsedArguments,
    },
    read_walker_native::sam::sam_specs,
    reads_with_same_umi::ReadsWithSameUMI,
    sam_file_gatk_read_writer_native::SAMFileGATKReadWriter,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::{Log, LogLevel}, SAMFileHeader, SortOrder},
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments};
use rupicard_jdk::java::{lang::{double, j_str::JStr}, util::random::Random};
use std::{ffi::OsString, process::ExitCode};

const FRACTION_TO_KEEP_NAME: &str = "fraction-to-keep";
const RANDOM_SEED: i64 = 142;

struct DownsampleByDuplicateSet {
    fractionToKeep: f64,
    rng: Random,
    outputWriter: SAMFileGATKReadWriter<'static>,
    numDuplicateReadSets: i32,
    numReads: i32,
}

impl DownsampleByDuplicateSet {
    fn fractionToKeep(args: &ParsedArguments<'_>) -> HtsResult<f64> {
        let Some(raw) = args.get(FRACTION_TO_KEEP_NAME) else { return Ok(0.0) };
        if raw == "null" {
            return Err(Failure(1, "Illegal argument value: Argument 'fraction-to-keep' is not a nullable argument type.".into()));
        }
        let fraction = double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument fraction-to-keep has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'.")))?;
        // Barclay accepts NaN. The comparison with nextDouble then always fails.
        if fraction < 0.0 || fraction > 1.0 {
            return Err(Failure(1, format!(
                "Argument fraction-to-keep has a bad value: {}. allowed range [0.0, 1.0].",
                double::toString(fraction))));
        }
        Ok(fraction)
    }

    fn onTraversalStart(
        header: &SAMFileHeader,
        args: &ParsedArguments<'_>,
        temp: Option<&std::path::Path>,
        fractionToKeep: f64,
    ) -> HtsResult<Self> {
        // HTSJDK merges unsorted streams by JVM object identity. An arbitrary
        // tie order can change molecular families and partial failure outputs.
        if args.values("input").len() > 1 && header.getSortOrder() == SortOrder::unsorted {
            return Err(Failure(69,
                "DownsampleByDuplicateSet cannot merge multiple unsorted inputs in the JVM-free build".into()));
        }
        // Keep the distinction between missing and explicitly cleared paths.
        // GATKTool reaches this dereference after checking traversal bounds.
        let Some(output) = scalarGATKPath(args, "output") else {
            let method = if scalarGATKPath(args, "reference").is_some() { "toPath" } else { "isCram" };
            return Err(exception("java.lang.NullPointerException", format!(
                "Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.{method}()\" because \"outputPathSpecifier\" is null"
            )));
        };
        let output = HtsPath::new(output).map_err(|e| Failure(2, e.to_string()))?;
        let path = output.toPath().map_err(|e| Failure(2, e.to_string()))?;
        let writer = createSAMWriterAtWithTemp("DownsampleByDuplicateSet", false, args, path, temp, || {
            let mut header = header.tryClone().map_err(|e| exception(e.className(), e))?;
            getHeaderForSAMWriter("DownsampleByDuplicateSet", &mut header, args)?;
            Ok(header)
        })?;
        Ok(Self {
            fractionToKeep,
            rng: Random::new(RANDOM_SEED),
            outputWriter: SAMFileGATKReadWriter::new(writer),
            numDuplicateReadSets: 0,
            numReads: 0,
        })
    }

    fn apply(&mut self, readsWithSameUMI: ReadsWithSameUMI) -> HtsResult<()> {
        if self.rng.nextDouble() < self.fractionToKeep {
            let size = readsWithSameUMI.getReads().len();
            for read in readsWithSameUMI.intoReads() {
                self.outputWriter.addRead(read)?;
            }
            self.numReads = self.numReads.wrapping_add(size as i32);
            self.numDuplicateReadSets = self.numDuplicateReadSets.wrapping_add(1);
        }
        Ok(())
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        self.outputWriter.close()
    }

    fn onTraversalSuccess(reads: i32, sets: i32, args: &ParsedArguments<'_>) {
        if matches!(args.get("verbosity").unwrap_or("INFO"), "INFO" | "DEBUG") {
            eprintln!("Wrote {reads} reads");
            eprintln!("Wrote {sets} duplicate read sets");
        }
        println!("Tool returned:\nSUCCESS");
    }
}

pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
    use DownsampleByDuplicateSet as Tool;
    const EXTRA_ARGS: &[Spec<'static>] = &[
        Spec::new(FRACTION_TO_KEEP_NAME, "", false, false),
        Spec::new(MIN_REQUIRED_READS_NAME, "", false, false),
        Spec::new(MIN_REQUIRED_READS_PER_STRAND_NAME, "", false, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("create-output-variant-md5", "OVM", true, false),
        Spec::new("lenient", "LE", true, false),
        Spec::new("sites-only-vcf-output", "", true, false),
        Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
        Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
        Spec::new("max-variants-per-shard", "", false, false),
        Spec::new("cloud-prefetch-buffer", "CPB", false, false),
        Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
    ];
    let mut specs = sam_specs(false, EXTRA_ARGS);
    for spec in &mut specs {
        if matches!(spec.name, "input" | "output") {
            // Required arguments are checked after resolving the filter descriptor.
            spec.required = false;
        }
        if matches!(spec.name, "input" | "read-index" | "output" | "reference" | "tmp-dir") {
            spec.taggable = true;
        }
    }
    let usage = ToolUsage::DownsampleByDuplicateSet;
    crate::variant_walker::native::report(withParsedArguments(args, &specs, Some(usage), |parsed| {
        // A nullable LogLevel is bound before descriptor validation.
        // LoggingUtils dereferences it only during CommandLineProgram startup.
        let level = parsed.get("verbosity");
        let (fraction, walker, filters) = crate::command_line_program_native::withVerbosity(
            level.filter(|v| *v != "null"),
            || {
                let fraction = Tool::fractionToKeep(parsed)?;
                DuplicateSetWalker::new(parsed).map(|(walker, filters)| (fraction, walker, filters))
            },
        ).inspect_err(|problem| {
            if problem.1.ends_with("' is required")
                || problem.1.contains("cannot be used in conjunction with argument(s)")
            {
                usage.print_read_interval_error_usage(parsed, problem);
            } else if problem.0 == 1 {
                usage.print_parse_error_usage();
            }
        })?;
        if level == Some("null") {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        }
        let logLevel = LogLevel::valueOf(level.unwrap_or("INFO"))
            .map_err(|e| Failure(1, e.to_string()))?;
        Log::withLogLevel(logLevel, || withCommandLineStartup(
            parsed, crate::gkl_bgzf::Level::Writer, Some(usage), |temp| {
            if matches!(level, None | Some("INFO" | "DEBUG" | "WARNING")) {
                crate::tool_status::warnOnToolStatus("DownsampleByDuplicateSet", crate::tool_status::ToolStatus::Beta);
            }
            let mut counts = (0, 0);
            walker.traverse(
                parsed, filters,
                |header| Tool::onTraversalStart(header, parsed, temp, fraction),
                Tool::apply,
                |tool| {
                    counts = (tool.numReads, tool.numDuplicateReadSets);
                    tool.closeTool()
                },
            )?;
            Tool::onTraversalSuccess(counts.0, counts.1, parsed);
            Ok(())
        }))
    }))
}
