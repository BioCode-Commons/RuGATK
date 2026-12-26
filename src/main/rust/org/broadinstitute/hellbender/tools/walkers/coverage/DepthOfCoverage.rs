//! Command-line and traversal logic for DepthOfCoverage.java.
#![allow(non_snake_case)]
use crate::{
    base_utils::isRegularBase,
    copy_number_argument_validation_utils::integer,
    coverage_output_writer::{CoverageOutputWriter, DEPTH_OF_COVERAGE_OUTPUT_FORMAT as OutputFormat},
    coverage_utils::{self, CountPileupType, PartitionCounts},
    depth_of_coverage_partitioned_data_store::DepthOfCoveragePartitionedDataStore as Profiles,
    doc_output_type::{Aggregation, Partition, PARTITIONS},
    failure::{Failure, HtsResult},
    locus_walker_by_interval::LocusWalkerByInterval,
    locus_walker_context::LocusWalkerContext,
    locus_walker_contexts::LocusWalker,
    simple_interval::SimpleInterval,
    tool_status::{warnOnToolStatus, ToolStatus},
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{collections::BTreeMap, ffi::OsStr, process::ExitCode};

struct DepthOfCoverage {
    minBaseQuality: i32,
    maxBaseQuality: i32,
    countType: CountPileupType,
    includeDeletions: bool,
    ignoreDeletionSites: bool,
    includeRefNBases: bool,
    omitLocusTable: bool,
    omitIntervals: bool,
    writer: CoverageOutputWriter,
    counts: Vec<PartitionCounts>,
    endpoints: Vec<i32>,
    coverageTotalsForEntireTraversal: Profiles,
    walker: LocusWalkerByInterval,
    activeCoveragePartitioner: BTreeMap<usize, Profiles>,
    perIntervalStatistics: BTreeMap<Partition, Vec<Vec<i32>>>,
}

fn badEnum(name: &str, raw: &str, kind: &str, choices: &str) -> Failure {
    Failure(1, format!(
        "Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {kind}. Allowed values are Possible values: {{{choices}}} "
    ))
}

fn quality(args: &ParsedArguments, name: &str, default: i32) -> HtsResult<i32> {
    let Some(raw) = args.get(name) else { return Ok(default) };
    let number = parseInt(&JStr::from(raw)).ok().and_then(|n| i8::try_from(n).ok())
        .ok_or_else(|| Failure(1, format!(
            "Argument {name} has a bad value: {raw}. Failure constructing 'Byte' from the string '{raw}'."
        )))?;
    if number < 0 {
        return Err(Failure(1, format!(
            "Argument {name} has a bad value: {number}. allowed range [0.0, 127.0]."
        )));
    }
    Ok(i32::from(number))
}

fn onIntervalEnd(
    key: usize, interval: &SimpleInterval,
    active: &mut BTreeMap<usize, Profiles>,
    writer: &mut CoverageOutputWriter,
    partitions: &[PartitionCounts],
    tables: &mut BTreeMap<Partition, Vec<Vec<i32>>>,
) -> HtsResult<()> {
    let profile = active.remove(&key).ok_or("Missing active interval coverage")?;
    for p in partitions {
        let stats = profile.getCoverageByAggregationType(p.partition);
        writer.writePerIntervalDepthInformation(
            &interval.to_string(), stats, p, Aggregation::interval,
        )?;
        let table = tables.entry(p.partition).or_insert_with(||
            vec![vec![0; stats.getEndpoints().len() + 1]; p.names.len()]
        );
        coverage_utils::updateTargetTable(table, stats);
    }
    Ok(())
}

impl LocusWalker for DepthOfCoverage {
    const REQUIRES_REFERENCE: bool = true;
    const REQUIRES_INTERVALS: bool = true;
    const NEEDS_READ_GROUPS: bool = true;
    const EMIT_EMPTY_LOCI: bool = true;
    const INCLUDE_NS: bool = true;
    const ARGUMENTS: &'static [Spec<'static>] = &[
        Spec::new("min-base-quality", "", false, false),
        Spec::new("max-base-quality", "", false, false),
        Spec::new("count-type", "", false, false),
        Spec::new("print-base-counts", "", true, false),
        Spec::new("omit-locus-table", "", true, false),
        Spec::new("omit-interval-statistics", "", true, false),
        Spec::new("omit-depth-output-at-each-base", "", true, false),
        Spec::new("omit-per-sample-statistics", "", true, false),
        Spec::new("calculate-coverage-over-genes", "gene-list", false, true),
        Spec::new("omit-genes-not-entirely-covered-by-traversal", "", true, false),
        Spec::new("output-format", "", false, false),
        Spec::new("include-ref-n-sites", "", true, false),
        Spec::new("start", "", false, false),
        Spec::new("stop", "", false, false),
        Spec::new("nBins", "", false, false),
        Spec::new("partition-type", "pt", false, true),
        Spec::new("include-deletions", "", true, false),
        Spec::new("ignore-deletion-sites", "", true, false),
        Spec::new("summary-coverage-threshold", "", false, true),
    ];

    fn getDefaultReadFilters() -> &'static [&'static str] {
        &["WellformedReadFilter", "NotDuplicateReadFilter", "NotSecondaryAlignmentReadFilter",
            "MappedReadFilter"]
    }

    fn needsReadNames(_args: &ParsedArguments) -> bool { false }

    fn onTraversalStart(
        args: &ParsedArguments, header: &SAMFileHeader, dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Self> {
        let minBaseQuality = quality(args, "min-base-quality", 0)?;
        let maxBaseQuality = quality(args, "max-base-quality", 127)?;
        let countType = match args.get("count-type").unwrap_or("COUNT_READS") {
            "COUNT_READS" => CountPileupType::Reads,
            "COUNT_FRAGMENTS" => CountPileupType::Fragments,
            "COUNT_FRAGMENTS_REQUIRE_SAME_BASE" => CountPileupType::FragmentsRequireSameBase,
            raw => return Err(badEnum("count-type",raw,"CountPileupType",
                "COUNT_READS, COUNT_FRAGMENTS, COUNT_FRAGMENTS_REQUIRE_SAME_BASE")),
        };
        let format = match args.get("output-format").unwrap_or("CSV") {
            "CSV" => OutputFormat::CSV,
            "TABLE" => OutputFormat::TABLE,
            raw => return Err(badEnum("output-format", raw,
                "DEPTH_OF_COVERAGE_OUTPUT_FORMAT", "TABLE, CSV")),
        };
        let parameter = |name: &str, default, min| -> HtsResult<i32> {
            let value = integer(args, name, default)?;
            if value < min {
                return Err(Failure(1, format!(
                    "Argument {name} has a bad value: {value}. minimum allowed value {min}"
                )));
            }
            Ok(value)
        };
        let start = parameter("start", 1, 0)?;
        let stop = parameter("stop", 500, 1)?;
        let nBins = parameter("nBins", 499, 0)?;
        let mut partitions = Vec::new();
        for raw in args.values("partition-type") {
            let p = PARTITIONS.iter().find(|p| raw == &format!("{p:?}")).ok_or_else(|| {
                badEnum("partition-type", raw, "Partition",
                    "readgroup, sample, library, platform, center, sample_by_platform, sample_by_center, sample_by_platform_by_center")
            })?;
            partitions.push(*p);
        }
        partitions.sort_unstable();
        partitions.dedup();
        if partitions.is_empty() { partitions.push(Partition::sample); }
        let mut thresholds = Vec::new();
        for raw in args.values("summary-coverage-threshold") {
            thresholds.push(parseInt(&JStr::from(raw.as_str())).map_err(|_| Failure(1, format!(
                "Argument summary-coverage-threshold has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
            )))?);
        }
        if thresholds.is_empty() { thresholds.push(15); }
        let flag = |name| args.get(name) == Some("true");
        let includeDeletions = flag("include-deletions");
        let omitIntervals = flag("omit-interval-statistics");
        let omitLocusTable = flag("omit-locus-table");
        if !args.values("calculate-coverage-over-genes").is_empty() {
            return Err(Failure(69, "DepthOfCoverage RefSeq gene aggregation is unavailable".into()));
        }
        if args.get("verbosity") != Some("ERROR") {
            warnOnToolStatus("DepthOfCoverage", ToolStatus::Beta);
        }
        let mut writer = CoverageOutputWriter::new(
            format, &partitions, args.get("output").ok_or("Missing output")?, false,
            flag("print-base-counts"), flag("omit-depth-output-at-each-base"),
            omitIntervals, flag("omit-per-sample-statistics"), omitLocusTable, thresholds,
        )?;
        let counts = partitions.into_iter()
            .map(|p| PartitionCounts::new(header, p)).collect::<HtsResult<Vec<_>>>()?;
        writer.writeCoverageOutputHeaders(&counts)?;
        let endpoints = coverage_utils::calculateCoverageHistogramBinEndpoints(start, stop, nBins)?;
        let coverageTotalsForEntireTraversal = Profiles::new(
            &counts, &endpoints, includeDeletions, omitLocusTable,
        );
        let walker = LocusWalkerByInterval::getIntervalObjectsToQueryOver(args, dictionary)?;
        Ok(Self {
            minBaseQuality, maxBaseQuality, countType, includeDeletions, omitIntervals,
            omitLocusTable, writer, counts, endpoints, coverageTotalsForEntireTraversal,
            ignoreDeletionSites: flag("ignore-deletion-sites"),
            includeRefNBases: flag("include-ref-n-sites"),
            walker, activeCoveragePartitioner: BTreeMap::new(),
            perIntervalStatistics: BTreeMap::new(),
        })
    }

    fn apply(&mut self, context: LocusWalkerContext) -> HtsResult<()> {
        if !self.omitIntervals {
            let keys = self.walker.apply(context.contig, context.start, |key, interval| {
                onIntervalEnd(key, interval, &mut self.activeCoveragePartitioner,
                    &mut self.writer, &self.counts, &mut self.perIntervalStatistics)
            })?;
            for &key in keys {
                self.activeCoveragePartitioner.entry(key).or_insert_with(|| Profiles::new(
                    &self.counts, &self.endpoints, self.includeDeletions, true,
                ));
            }
        }
        if self.includeRefNBases || isRegularBase(context.getReferenceContext().ok_or("Missing reference")?) {
            coverage_utils::getBaseCountsByPartition(
                &context, self.minBaseQuality, self.maxBaseQuality, self.countType, &mut self.counts,
                self.includeDeletions && !self.ignoreDeletionSites,
            )?;
            self.writer.writePerLocusDepthSummary(
                context.contig, context.start, &self.counts, self.includeDeletions,
            )?;
            self.coverageTotalsForEntireTraversal.addLocusData(&self.counts);
            for profile in self.activeCoveragePartitioner.values_mut() {
                profile.addLocusData(&self.counts);
            }
        }
        Ok(())
    }

    fn onTraversalSuccess(&mut self) -> HtsResult<()> {
        self.walker.finish(|key, interval| {
            onIntervalEnd(key, interval, &mut self.activeCoveragePartitioner,
                &mut self.writer, &self.counts, &mut self.perIntervalStatistics)
        })?;
        for (&p, table) in &self.perIntervalStatistics {
            self.writer.writeOutputIntervalStatistics(p, table, &self.endpoints, Aggregation::interval)?;
        }
        for p in &self.counts {
            self.writer.writeCumulativeOutputSummaryFiles(
                self.coverageTotalsForEntireTraversal.getCoverageByAggregationType(p.partition), p,
            )?;
        }
        if !self.omitLocusTable {
            for p in &self.counts {
                self.writer.writePerLocusCumulativeCoverageMetrics(
                    self.coverageTotalsForEntireTraversal.getCoverageByAggregationType(p.partition), p,
                )?;
            }
        }
        self.writer.close()?;
        println!("Tool returned:\nsuccess");
        Ok(())
    }

    fn closeTool(self) -> HtsResult<()> { Ok(()) }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    DepthOfCoverage::run_os(args)
}
