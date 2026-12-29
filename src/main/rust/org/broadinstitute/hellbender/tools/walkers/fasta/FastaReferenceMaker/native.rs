//! FastaReferenceMaker.java, local indexed FASTA input and RuHTSJDK output.
#![allow(non_snake_case)]

use crate::{
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    gatk_tool_native::{sequences, InputHeaders},
    genome_loc_sorted_set_native::createSetFromSequenceDictionary,
    main_program::ToolUsage,
    optional_interval_argument_collection::OptionalIntervalArgumentCollection,
    progress_meter::ProgressMeter,
    queryname_sam::{exception, withParsedArguments},
    read_input_argument_collection::{READ_INDEX, READ_VALIDATION_STRINGENCY},
    read_walker_native::{
        filter_options::native::{checkResolvedInstances, validateWalkerPlugins},
        bindOptionalReadPaths, library, sam::ReadToolOptions, ReadArguments, ReadsPathDataSource,
    },
    reference_utils_native::loadFastaDictionaryPath,
    reference_walker_native::{traversePathWithIntervals, ReferenceWalker},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    standard_argument_definitions as names,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        reference::{FastaReferenceWriter, FastaReferenceWriterBuilder, FastaReferenceWriterError},
        SAMSequenceDictionary,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode, sync::LazyLock};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    // Validate required scalars after Barclay has converted supplied values.
    Spec::new("output", "O", false, false),
    Spec::new("line-width", "", false, false),
    Spec::new(names::TMP_DIR_NAME, "", false, false).taggable(),
    Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    Spec::new("sequence-dictionary", "sequence-dictionary", false, false).taggable(),
    Spec::new("disable-sequence-dictionary-validation", "disable-sequence-dictionary-validation", true, false),
    Spec::new("seconds-between-progress-updates", "seconds-between-progress-updates", false, false),
    Spec::new("cloud-index-prefetch-buffer", "CIPB", false, false),
    Spec::new("cloud-prefetch-buffer", "CPB", false, false),
    Spec::new("gcs-max-retries", "gcs-retries", false, false),
    Spec::new("gcs-project-for-requester-pays", "", false, false),
    // These GATKTool options are converted by Barclay for every traversal.
    // SAM and VCF writer settings never control FASTA or its sidecars.
    Spec::new(names::LENIENT_LONG_NAME, names::LENIENT_SHORT_NAME, true, false),
    Spec::new(names::ADD_OUTPUT_SAM_PROGRAM_RECORD, names::ADD_OUTPUT_SAM_PROGRAM_RECORD, true, false),
    Spec::new(names::ADD_OUTPUT_VCF_COMMANDLINE, names::ADD_OUTPUT_VCF_COMMANDLINE, true, false),
    Spec::new(names::CREATE_OUTPUT_VARIANT_INDEX_LONG_NAME, names::CREATE_OUTPUT_VARIANT_INDEX_SHORT_NAME, true, false),
    Spec::new(names::CREATE_OUTPUT_VARIANT_MD5_LONG_NAME, names::CREATE_OUTPUT_VARIANT_MD5_SHORT_NAME, true, false),
    Spec::new(names::SITES_ONLY_LONG_NAME, "", true, false),
    Spec::new(names::MAX_VARIANTS_PER_SHARD_LONG_NAME, "", false, false),
    Spec::new(names::DISABLE_BAM_INDEX_CACHING_LONG_NAME, names::DISABLE_BAM_INDEX_CACHING_SHORT_NAME, true, false),
    Spec::new(names::INPUT_LONG_NAME, names::INPUT_SHORT_NAME, false, true).taggable(),
    READ_INDEX.taggable(),
    READ_VALIDATION_STRINGENCY,
    crate::optional_reference_input_argument_collection::REFERENCE.taggable(),
    OptionalIntervalArgumentCollection::INTERVALS,
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
];

static ARGUMENTS: LazyLock<Vec<Spec<'static>>> = LazyLock::new(|| {
    let mut options = OPTIONS.to_vec();
    options.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
    options.extend(crate::read_walker_native::ARGS.iter().filter(|s| matches!(
        s.name, "read-filter" | "inverted-read-filter" | "disable-read-filter" |
            "disable-tool-default-read-filters" | "minimum-mapping-quality" | "maximum-mapping-quality"
    )).copied());
    options.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    options
});

pub(crate) struct FastaReferenceMaker<'a> {
    output: &'a str,
    basesPerLine: i32,
    writer: Option<FastaReferenceWriter<'static>>,
    progressMeter: Option<ProgressMeter<'static>>,
    readFilterArguments: Option<&'a ParsedArguments<'a>>,
    contigCount: i32,
    currentSequenceStartPosition: i32,
    lastPosition: Option<SimpleInterval>,
    sequence: Vec<u8>,
}

fn writerException(error: FastaReferenceWriterError) -> Failure {
    Failure(3, format!("{}: {error}", error.className()))
}

impl<'a> FastaReferenceMaker<'a> {
    pub(crate) fn new(output: &'a str, width: Option<&str>) -> HtsResult<Self> {
        Ok(Self::withLineWidth(output, Self::parseLineWidth(width)?))
    }

    fn parseLineWidth(width: Option<&str>) -> HtsResult<i32> {
        match width {
            None => Ok(FastaReferenceWriter::DEFAULT_BASES_PER_LINE),
            Some(value) => parseInt(&JStr::from(value)).map_err(|_| Failure(1, format!(
                "Argument line-width has a bad value: {value}. Failure constructing 'Integer' from the string '{value}'."
            ))),
        }
    }

    fn withLineWidth(output: &'a str, basesPerLine: i32) -> Self {
        Self {
            output,
            basesPerLine,
            writer: None,
            progressMeter: None,
            readFilterArguments: None,
            contigCount: 0,
            currentSequenceStartPosition: 0,
            lastPosition: None,
            sequence: Vec::with_capacity(10_000),
        }
    }

    // Input chunks are gapless and sorted. A change in the reference cache
    // never starts a new output record. Neither do adjacent -L intervals.
    pub(crate) fn addToReference(
        &mut self,
        contig: &str,
        start: i32,
        end: i32,
        bases: &[u8],
    ) -> HtsResult<()> {
        self.advancePosition(contig, start, end)?;
        self.sequence.extend_from_slice(bases);
        Ok(())
    }

    fn advancePosition(&mut self, contig: &str, start: i32, end: i32) -> HtsResult<()> {
        if let Some(previous) = &self.lastPosition {
            if previous.getContig() != contig || start > previous.getEnd().saturating_add(1) {
                self.finalizeSequence()?;
                self.initializeNewSequence(start);
            }
        } else {
            self.initializeNewSequence(start);
        }
        self.lastPosition = Some(SimpleInterval::new(Some(contig), end, end).map_err(user)?);
        Ok(())
    }

    fn finalizeSequence(&mut self) -> HtsResult<()> {
        let last = self.lastPosition.as_ref().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.SimpleInterval.getContig()\" because \"this.lastPosition\" is null".into()
        ))?;
        let description = format!(
            "{}:{}-{}",
            last.getContig(),
            self.currentSequenceStartPosition,
            last.getEnd()
        );
        let writer = self
            .writer
            .as_mut()
            .ok_or_else(|| Failure(3, "FASTA writer is not open".into()))?;
        writer
            .appendSequenceWithWidth(
                &self.contigCount.to_string(),
                description.as_str(),
                self.basesPerLine,
                &self.sequence,
            )
            .map_err(|error| match error {
                FastaReferenceWriterError::Io(_) => {
                    user(format!("Failed while writing {}.", self.output))
                }
                other => writerException(other),
            })?;
        Ok(())
    }

    fn initializeNewSequence(&mut self, start: i32) {
        self.contigCount = self.contigCount.wrapping_add(1);
        self.currentSequenceStartPosition = start;
        self.sequence.clear();
    }
}

impl ReferenceWalker for FastaReferenceMaker<'_> {
    fn onTraversalStart(&mut self) -> HtsResult<()> {
        let output = HtsPath::new(self.output).map_err(user)?;
        // IOUtils.getPath resolves a valid file: URI before the writer's
        // IOException handler. URI component errors are argument exceptions.
        let path = output.toPath().map_err(crate::gatk_path::inputPathFailure)?;
        let writer = FastaReferenceWriterBuilder::new()
            .setFastaFile(path)
            .setBasesPerLine(self.basesPerLine)
            .build()
            .map_err(|error| match error {
                FastaReferenceWriterError::Io(_) => user(format!(
                    "Couldn't create {}, encountered exception: {}",
                    self.output,
                    path.display()
                )),
                other => writerException(other),
            })?;
        self.writer = Some(writer);
        if let Some(meter) = &mut self.progressMeter {
            meter.start()?;
        }
        // ReferenceWalker.makeReadFilter runs after the output is open.
        // Only a walker with reads assigns a header to the resolved filters.
        if let Some(args) = self.readFilterArguments {
            checkResolvedInstances(args)?;
            library::initialize_header_arguments(args)?;
        }
        Ok(())
    }

    fn apply(&mut self, contig: &str, start: i32, bases: &[u8]) -> HtsResult<()> {
        let end = (i64::from(start) + bases.len() as i64 - 1) as i32;
        self.addToReference(contig, start, end, bases)?;
        if let Some(meter) = &mut self.progressMeter {
            // ReferenceWalker updates once per base. Keep those same clock
            // checkpoints without a second pass over the sequence bytes.
            let step = ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS;
            let mut next = i64::from(start);
            let stop = i64::from(end) + 1;
            while next < stop {
                let count = (step - meter.numRecordsProcessed() % step).min(stop - next);
                next += count;
                meter.update_by(|| Ok(Some((contig.to_owned(), (next - 1) as i32))), count)?;
            }
        }
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        if let Some(meter) = &mut self.progressMeter {
            meter.stop()?;
        }
        self.finalizeSequence()
    }

    fn closeTool(&mut self) -> HtsResult<()> {
        if let Some(mut writer) = self.writer.take() {
            match writer.close() {
                Ok(()) | Err(FastaReferenceWriterError::IllegalState(_)) => {}
                Err(FastaReferenceWriterError::Io(e)) => {
                    return Err(user(format!("Failed to write fasta due to {e}")))
                }
                Err(e) => return Err(writerException(e)),
            }
        }
        Ok(())
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let usage = ToolUsage::FastaReferenceMaker;
    withParsedArguments(args, &ARGUMENTS, Some(usage), |parsed| {
        for warning in &parsed.warnings {
            eprintln!("WARN  NamedArgumentDefinition - {warning}");
        }
        let arguments = bindOptionalReadPaths(parsed, || {
            let width = parsed.get("line-width");
            if width == Some("null") {
                return Err(Failure(1, "Illegal argument value: Argument 'line-width' is not a nullable argument type.".into()));
            }
            FastaReferenceMaker::parseLineWidth(width)
        }).inspect_err(|_| usage.print_parse_error_usage())?;
        let filters = library::has_header_arguments(parsed);
        if filters {
            library::validate_bound_header_arguments(parsed)
                .and_then(|_| validateWalkerPlugins(parsed, &["WellformedReadFilter"], true))
                .inspect_err(|_| usage.print_parse_error_usage())?;
        }
        let missing = |name: &str| {
            usage.print_parse_error_usage();
            Failure(1, format!("Argument {name} was missing: Argument '{name}' is required"))
        };
        let output = parsed.get("output").ok_or_else(|| missing("output"))?;
        if !parsed.has("reference") {
            return Err(missing("reference"));
        }
        if filters {
            library::check_header_arguments(parsed)
                .inspect_err(|error| usage.print_read_interval_error_usage(parsed, error))?;
        }
        arguments.start("FastaReferenceMaker", |bound, temp| {
            let ReadArguments {
                reads: readPaths, reference, master, intervals, output: basesPerLine, seconds, ..
            } = bound;
            let limited = !parsed.values("intervals").is_empty() || !parsed.values("exclude-intervals").is_empty();
            let mut tool = FastaReferenceMaker::withLineWidth(output, basesPerLine);
            if filters && !readPaths.sources.is_empty() {
                tool.readFilterArguments = Some(parsed);
            }
            // IOUtils.getPath checks the output at traversal startup, after
            // reference and interval initialization, even on a cleared reference.
            let checkOutput = || {
                // GATKTool validates its progress interval after dictionaries and
                // intervals, even when the current log level hides all updates.
                if !(seconds > 0.0) {
                    return Err(exception("java.lang.IllegalArgumentException", "secondsBetweenUpdates must be > 0.0"));
                }
                if output == "null" {
                    return Err(Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into()));
                }
                Ok(())
            };
            let traverse = || {
                if infoEnabled() && seconds > 0.0 {
                    let mut meter = ProgressMeter::new(seconds)?;
                    meter.setRecordLabel("bases")?;
                    tool.progressMeter = Some(meter);
                }
                // GATKTool loads the master before the reference, even when
                // cross-validation was disabled. Only explicit intervals use it.
                let master = master.as_ref().map(loadFastaDictionaryPath).transpose()?;
                let path = reference.as_ref().map(GATKPath::toPath).transpose()?;
                let mut reads = None;
                let prepare = |reference: Option<&SAMSequenceDictionary>| -> HtsResult<Option<Vec<SimpleInterval>>> {
                    // GATKTool initializes optional reads after the reference.
                    // This walker only consumes their header, never a read cursor.
                    if !readPaths.sources.is_empty() {
                        reads = Some(ReadsPathDataSource::openBound(parsed, path, true, readPaths)?);
                    }
                    let reads = reads.as_ref();
                    let readDictionary = reads.map(|s| s.getHeader().getSequenceDictionary());
                    let ranges = if limited {
                        let dictionary = master.as_ref().or(reference).or(readDictionary).ok_or_else(|| user(concat!(
                            "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                            "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                            "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                            "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
                        )))?;
                        Some(intervals.resolve(parsed, dictionary)
                            .map(|(ranges, _)| ranges)
                            .inspect_err(|error| usage.print_read_interval_error_usage(parsed, error))?)
                    } else {
                        None
                    };
                    if parsed.get("disable-sequence-dictionary-validation") != Some("true") {
                        if let (Some(source), Some(dict)) = (reads, readDictionary) {
                            InputHeaders::validate_read_headers(
                                master.as_ref(), reference.map(sequences).transpose()?, dict, source.has_cram,
                            )?;
                        } else if let (Some(master), Some(reference)) = (&master, reference) {
                            validateDictionaries(
                                "master sequence dictionary", &sequences(master)?,
                                "reference", &sequences(reference)?, false,
                            )?;
                        }
                    }
                    checkOutput()?;
                    Ok(ranges)
                };
                let result = if let Some(path) = path {
                    traversePathWithIntervals(path, &mut tool, |dictionary| {
                        match prepare(Some(dictionary))? {
                            Some(ranges) => Ok(ranges),
                            None => createSetFromSequenceDictionary(dictionary),
                        }
                    })
                } else {
                    // An explicit untagged null satisfies Barclay's -R presence
                    // check. Even with a dictionary there is no reference source.
                    prepare(None).and_then(|ranges| {
                        let result = tool.onTraversalStart().and_then(|_| match ranges {
                            None => Err(Failure(3, concat!(
                                "java.lang.NullPointerException: Cannot invoke \"java.util.List.iterator()\" because the return value of ",
                                "\"org.broadinstitute.hellbender.engine.ReferenceWalker.getTraversalIntervals()\" is null"
                            ).into())),
                            Some(ranges) if ranges.is_empty() => tool.onTraversalSuccess(),
                            Some(_) => Err(Failure(3, concat!(
                                "java.lang.NullPointerException: Cannot invoke ",
                                "\"org.broadinstitute.hellbender.engine.ReferenceDataSource.getSequenceDictionary()\" ",
                                "because \"this.dataSource\" is null"
                            ).into())),
                        });
                        // doWork's try-with-resources preserves the first failure.
                        result.and(tool.closeTool())
                    })
                };
                result.and(reads.as_mut().map_or(Ok(()), ReadsPathDataSource::close))
            };
            // The inherited switches select native codecs. RuHTSJDK already
            // decodes compressed input natively under either inflater setting.
            let useDefault = parsed.get(names::USE_JDK_DEFLATER_LONG_NAME) == Some("true");
            if useDefault || (cfg!(feature = "gkl-bgzf") && temp.is_some()) {
                crate::gkl_bgzf::with_temp_path(
                    crate::gkl_bgzf::Level::Launcher, useDefault, temp, traverse,
                )
            } else {
                crate::with_reference_output_compression(output, traverse)
            }
        })
    })
}

pub fn run(args: &[String]) -> Result<(), String> {
    instanceMain(args).map_err(|error| error.to_string())
}

pub fn run_cli(args: &[String]) -> ExitCode {
    run_os(args)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
