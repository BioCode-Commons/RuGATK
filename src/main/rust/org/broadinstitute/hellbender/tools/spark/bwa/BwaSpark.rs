//! GATK 4.7.0.0 BwaSpark, local partition of reads with default filters.
#![allow(non_snake_case)]
use crate::{
    bwa_argument_collection::BwaArgumentCollection, bwa_spark_engine::BwaSparkEngine,
    failure::HtsResult,
};
use ruhtsjdk::htsjdk::samtools::{GroupOrder, SAMFileHeader, SAMRecord, SortOrder};

#[derive(Default)]
pub struct BwaSpark {
    pub bwaArgs: BwaArgumentCollection,
}
impl BwaSpark {
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn requiresReads(&self) -> bool {
        true
    }
    pub fn getDefaultReadFilters(&self) -> impl Fn(&SAMRecord) -> bool {
        |record| !record.isSecondaryOrSupplementary() && record.getReadLength() > 0
    }
    /// The caller resolves the image, preserves input partition boundaries
    /// and passes the resulting records to the Spark sink in order.
    pub fn runTool(
        &self,
        bwaEngine: &BwaSparkEngine,
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<SAMRecord>> {
        let filter = self.getDefaultReadFilters();
        if self.bwaArgs.singleEndAlignment {
            bwaEngine.alignUnpaired(reads.iter().filter(|read| filter(read)))
        } else {
            let mut out = bwaEngine.alignPaired(reads)?;
            out.retain(filter);
            Ok(out)
        }
    }
}

use crate::{
    bwa_mem_index_cache::BwaMemIndex,
    failure::Failure,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    read_walker_native::{self, library, read_filter::ReadFilter},
    reads_spark_sink::{self, ReadsSparkSink},
    reads_spark_source::ReadsSparkSource,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{process::ExitCode, sync::Arc};

/// Local, one-input-partition executor. The resolver must supply an
/// already trusted BWA image. This layer never opens a caller-supplied
/// binary image as a native index or invokes Spark workers.
pub fn run_local(
    argv: &[String],
    resolve: impl FnOnce(&str) -> Result<Arc<BwaMemIndex>, Failure>,
) -> ExitCode {
    report(instanceMain::<BwaSpark>(argv, resolve))
}

pub(crate) fn run_os<T: LocalAlignmentJob>(args: &[std::ffi::OsString]) -> ExitCode {
    let run = || -> HtsResult<()> {
        let argv = args.iter()
            .map(|arg| arg.to_str().map(str::to_owned).ok_or("Invalid UTF-8 argument"))
            .collect::<Result<Vec<_>, _>>()?;
        instanceMain::<T>(&argv, |image| BwaMemIndex::openPinnedImage(image).map(Arc::new))
    };
    report(run())
}

pub(crate) trait LocalAlignmentJob: Sized {
    const TOOL: &'static str;
    const EXTRA_ARGS: &'static [Spec<'static>] = &[];
    const ALWAYS_PAIRED: bool = false;
    const DEFAULT_FILTERS: &'static [&'static str];
    const SORT_TO_HEADER: bool = false;
    fn new(args: &ParsedArguments<'_>) -> HtsResult<Self>;
    fn runTool(
        &mut self,
        _args: &ParsedArguments<'_>,
        _header: &SAMFileHeader,
        _records: &mut [SAMRecord],
    ) -> HtsResult<()> {
        Ok(())
    }
}

impl LocalAlignmentJob for BwaSpark {
    const TOOL: &'static str = "BwaSpark";
    const DEFAULT_FILTERS: &'static [&'static str] =
        &["PrimaryLineReadFilter", "SeqIsStoredReadFilter"];
    fn new(_: &ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self::default())
    }
}

pub(crate) fn instanceMain<T: LocalAlignmentJob>(
    argv: &[String],
    resolve: impl FnOnce(&str) -> HtsResult<Arc<BwaMemIndex>>,
) -> HtsResult<()> {
    use BwaArgumentCollection as A;
    let mut specs = Vec::from(reads_spark_sink::ARGUMENTS);
    specs.extend([
        Spec::new(
            A::SINGLE_END_ALIGNMENT_FULL_NAME,
            A::SINGLE_END_ALIGNMENT_SHORT_NAME,
            true,
            false,
        ),
        Spec::new(
            A::BWA_MEM_INDEX_IMAGE_FULL_NAME,
            A::BWA_MEM_INDEX_IMAGE_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(
            crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
            "",
            false,
            false,
        ),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        #[cfg(feature = "htsjdk-libdeflate")]
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
    ]);
    for mut spec in read_walker_native::ARGS.iter().copied() {
        match spec.name {
            "reference" | "output" => spec.required = true,
            "disable-bam-index-caching"
            | "add-output-sam-program-record"
            | "add-output-vcf-command-line"
            | "disable-sequence-dictionary-validation" => continue,
            _ => {}
        }
        specs.push(spec);
    }
    specs.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    specs.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
    specs.extend_from_slice(T::EXTRA_ARGS);
    let parser = CommandLineArgumentParser::new(&specs);
    let args = parser
        .parseArguments(argv)
        .map_err(|e| Failure(1, e.message))?;
    crate::command_line_program_native::checkTempDir(args.get("tmp-dir"))?;
    let bwaArgs = A {
        indexImageFile: args
            .get(A::BWA_MEM_INDEX_IMAGE_FULL_NAME)
            .map(str::to_owned),
        singleEndAlignment: !T::ALWAYS_PAIRED && args.get(A::SINGLE_END_ALIGNMENT_FULL_NAME) == Some("true"),
    };
    let mut job = T::new(&args)?;
    let program = SparkCommandLineProgram::new(T::TOOL, &args);
    program.doWorkWithProperties(&args, reads_spark_sink::takeUMask, |context, mask| {
        let mut settings = reads_spark_sink::validateArguments(&args)?;
        settings.useJdkDeflater = args.get("use-jdk-deflater") == Some("true");
        settings.permissions = crate::non_checksum_local_file_system::OutputPermissions::getUMask(mask)
            .map_err(|message| Failure(3, message))?;
        let reference = args.get("reference").ok_or("Missing reference")?;
        let spec = HtsPath::new(reference).map_err(user)?;
        let (referencePath, dict) = GATKSparkTool::initializeReference(&spec)?;
        if args.values("input").len() > 1 {
            return Err(user(
                "Sorry, we only support a single reads input for for this spark tool.",
            ));
        }
        let input = args.get("input").ok_or("Missing reads")?;
        let path = HtsPath::new(input).map_err(user)?;
        let split = bamPartitionSplitSize(&args)?;
        let source =
            ReadsSparkSource::new(input, &args, Some(referencePath), context.workers, split)?;
        let length = path.toPath().map_err(user)?.metadata().map_err(user)?.len();
        let (limit, parts) = ReadsSparkSource::bamPartitionLayout(
            length,
            split,
            args.get("use-nio") == Some("true"),
        );
        if !path.isBam() || parts != 1 || length > limit {
            return Err(Failure(
                69,
                "Local BwaSpark requires one BAM input partition.".into(),
            ));
        }

        let sharded = args.get("sharded-output") == Some("true");
        if (T::SORT_TO_HEADER || sharded) && settings.getRecommendedNumReducers(length) > 1 {
            return Err(Failure(
                69,
                format!("Local {} supports one reducer for sorted output.", T::TOOL),
            ));
        }
        // BwaSpark selects NoValidationCollection because unaligned
        // inputs need not have a matching sequence dictionary.
        let (intervals, unmapped) = GATKSparkTool::initializeIntervals(&args, Some(&dict))?;
        let header = BwaSparkEngine::prepareHeader(source.sharedHeader(), Some(&dict))?;
        let mut filters = read_walker_native::sam::spark_filters(
            &args,
            T::DEFAULT_FILTERS,
        )?;
        let output = args.get("output").ok_or("Missing output")?;
        // A queryname shuffle for duplicate marking forces Spark to
        // evaluate the preceding alignment stage before output staging.
        let shuffle = T::ALWAYS_PAIRED && header.getSortOrder() != SortOrder::queryname
            && header.getGroupOrder() != GroupOrder::query;
        let compute = || -> HtsResult<Vec<SAMRecord>> {
            // Spark opens the worker index when this partition is evaluated.
            // Errors must leave the same staging directory as the Spark writer.
            let index = resolve(&bwaArgs.imageForReference(reference))?;
            let engine = BwaSparkEngine::fromBroadcast(index, header.clone());
            let mut input = Vec::new();
            let prefilter = if bwaArgs.singleEndAlignment {
                std::mem::take(&mut filters)
            } else {
                Vec::new()
            };
            source.forEachOwnedRead(prefilter, intervals.as_deref(), unmapped, |read| {
                input.push(read);
                Ok(())
            })?;
            let mut records = if bwaArgs.singleEndAlignment {
                engine.alignUnpaired(&input)?
            } else {
                let mut filter =
                    ReadFilter::fromList(&mut filters, header.getSequenceDictionary())?;
                let mut records = engine.alignPaired(&input)?;
                let mut error = None;
                records.retain(|read| {
                    if error.is_some() {
                        return false;
                    }
                    match filter.test(read) {
                        Ok(keep) => keep,
                        Err(e) => {
                            error = Some(e);
                            false
                        }
                    }
                });
                if let Some(e) = error {
                    return Err(e);
                }
                records
            };
            drop(input);
            job.runTool(&args, &header, &mut records)?;
            if T::SORT_TO_HEADER || sharded {
                ReadsSparkSink::sortSamRecordsToMatchHeader(&mut records, &header, 1, 0)?;
            }
            Ok(records)
        };
        if shuffle {
            let reads = compute()?;
            ReadsSparkSink::writeLazySinglePartition(&args, header.clone(), settings, output, || Ok(reads))
        } else {
            ReadsSparkSink::writeLazySinglePartition(&args, header.clone(), settings, output, compute)
        }
    })
}
