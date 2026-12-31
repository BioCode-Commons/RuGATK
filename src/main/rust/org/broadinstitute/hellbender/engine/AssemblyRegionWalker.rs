//! Per-shard sampler creation after assembly-region arguments are validated.
#![allow(non_snake_case)]
use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection, failure::HtsResult,
    positional_downsampler_native::shared::PositionalDownsampler,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::borrow::Borrow;

pub fn nonRandomDownsamplingMode() -> bool {
    false
}

pub fn createDownsampler<'h, R: Borrow<SAMRecord> + Clone>(
    assemblyRegionArgs: &AssemblyRegionArgumentCollection,
    header: &'h SAMFileHeader,
    nonRandomDownsamplingMode: bool,
) -> HtsResult<Option<PositionalDownsampler<'h, R>>> {
    let size = assemblyRegionArgs.maxReadsPerAlignmentStart;
    (size > 0)
        .then(|| PositionalDownsampler::new(size, header, nonRandomDownsamplingMode))
        .transpose()
}

use crate::{
    igv_utils::{printIGVFormatHeader, printIGVFormatRow},
    interval_utils::assembly::groupIntervalsByContig,
    multi_interval_local_read_shard_native::MultiIntervalLocalReadShard,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use std::io::{self, Write};

/// The traversal interval set comes from the user intervals or the complete
/// reads dictionary. Each contig gets an independent downsampler.
pub fn makeReadShards<'a, F>(
    intervals: &[SimpleInterval],
    assemblyRegionArgs: &AssemblyRegionArgumentCollection,
    dictionary: &SAMSequenceDictionary,
    readsSource: &'a F,
) -> HtsResult<Vec<MultiIntervalLocalReadShard<'a, F>>> {
    groupIntervalsByContig(intervals)
        .map(|group| {
            MultiIntervalLocalReadShard::new(
                group,
                assemblyRegionArgs.assemblyRegionPadding,
                dictionary,
                readsSource,
            )
        })
        .collect()
}

/// Called only if assembly-region-out is enabled and its stream is open.
pub fn initializeAssemblyRegionOutputStreams(out: &mut impl Write) -> io::Result<()> {
    printIGVFormatHeader(out, "line", &["AssemblyRegions"])
}

/// Called after the walker has applied forceActive and before apply().
pub fn writeAssemblyRegion(
    out: &mut impl Write,
    span: &SimpleInterval,
    isActive: bool,
) -> io::Result<()> {
    let start = SimpleInterval::new(Some(span.getContig()), span.getStart(), span.getStart())
        .expect("the start of a validated interval is a valid locus");
    printIGVFormatRow(out, &start, "end-marker", &[0.0])?;
    printIGVFormatRow(
        out,
        span,
        &format!("size={}", span.size()),
        &[if isActive { 1.0 } else { -1.0 }],
    )
}

/// Called after the GATKTool input and dictionary checks. A missing interval
/// argument means whole-contig coverage. An explicitly empty list stays empty.
pub fn onStartup<'a, F>(
    userIntervals: Option<&[SimpleInterval]>,
    assemblyRegionArgs: &AssemblyRegionArgumentCollection,
    dictionary: &SAMSequenceDictionary,
    readsSource: &'a F,
) -> HtsResult<Vec<MultiIntervalLocalReadShard<'a, F>>> {
    assemblyRegionArgs.validate().map_err(|mut error| {
        // Main catches CommandLineException before UserException.
        if error.1.starts_with(
            "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue:",
        ) {
            error.0 = 1;
        }
        error
    })?;
    let all;
    let intervals = match userIntervals {
        Some(list) => list,
        None => {
            all = crate::genome_loc_sorted_set_native::createSetFromSequenceDictionary(dictionary)?;
            &all
        }
    };
    makeReadShards(intervals, assemblyRegionArgs, dictionary, readsSource)
}

/// Merge intersecting padded intervals before opening a shared indexed stream.
pub(crate) fn readsForShard<'a>(
    reads: &'a mut crate::read_walker_native::ReadsPathDataSource<'_>,
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    paddedSpans: &[crate::simple_interval::SimpleInterval],
) -> HtsResult<Box<dyn Iterator<Item = HtsResult<ruhtsjdk::htsjdk::samtools::SAMRecord>> + 'a>> {
    use crate::variant_walker_base_native::internal;
    use ruhtsjdk::htsjdk::samtools::QueryInterval;
    let mut query = paddedSpans
        .iter()
        .map(|i| {
            QueryInterval::new(
                header.getSequenceIndex(i.getContig()),
                i.getStart(),
                i.getEnd(),
            )
            .map_err(internal)
        })
        .collect::<HtsResult<Vec<_>>>()?;
    query = QueryInterval::optimizeIntervals(&mut query);
    reads.setTraversalBounds(&query, false)?;
    reads.iteratorForIntervals(&query)
}
