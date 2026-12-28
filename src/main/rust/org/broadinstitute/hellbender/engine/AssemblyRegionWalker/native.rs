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
#[cfg(not(feature = "htsjdk-jni"))]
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

use crate::{
    assembly_region::ReadBackedAssemblyRegion,
    assembly_region_evaluator::AssemblyRegionEvaluator,
    assembly_region_iterator::AssemblyRegionIterator,
    reads_downsampling_iterator_native::shared::ReadsDownsamplingIterator,
    reference_context_native::ReferenceContext,
};
use rupicard_jdk::java::util::random::Random;
use std::{cell::RefCell, rc::Rc, sync::Arc};

/// One contig's lazy, transformed and filtered read stream. Use the original
/// intervals for activity, even though the reader queried their padded union.
/// Keep the same RNG across the optional per-shard sampler and the caller.
#[allow(clippy::too_many_arguments)]
pub fn processReadShard<'a, E: AssemblyRegionEvaluator<F>, F>(
    intervals: &'a [SimpleInterval],
    reads: impl Iterator<Item = HtsResult<SAMRecord>> + 'a,
    header: &'a Arc<SAMFileHeader>,
    reference: Option<&'a mut ReferenceContext>,
    features: Option<&'a mut F>,
    evaluator: E,
    args: &'a AssemblyRegionArgumentCollection,
    trackPileups: bool,
    nonRandomDownsamplingMode: bool,
    random: &'a RefCell<Random>,
    mut beforeApply: impl FnMut(&ReadBackedAssemblyRegion<Rc<SAMRecord>>) -> HtsResult<()>,
    mut apply: impl FnMut(
        &mut ReadBackedAssemblyRegion<Rc<SAMRecord>>,
        Option<&mut ReferenceContext>,
        Option<&mut F>,
    ) -> HtsResult<()>,
    mut progress: impl FnMut(&SimpleInterval),
) -> HtsResult<()> {
    // Rc also lets the sampler track the last read even when it was
    // discarded. A rejected read never enters the activity read cache.
    let mut direct = Some(reads.map(|r| r.map(Rc::new)));
    let mut sampled = match createDownsampler(args, header, nonRandomDownsamplingMode)? {
        Some(sampler) => Some(ReadsDownsamplingIterator::new(
            direct.take().expect("unsampled reads"),
            sampler,
            &mut random.borrow_mut(),
        )?),
        None => None,
    };
    let stream = std::iter::from_fn(move || match &mut sampled {
        Some(iter) => iter.hasNext().then(|| iter.next(&mut random.borrow_mut())),
        None => direct.as_mut()?.next(),
    });
    let mut iter = AssemblyRegionIterator::withReads(
        intervals, stream, Arc::clone(header), reference, features, evaluator, args, trackPileups,
    )?;
    while iter.hasNext() {
        // Fetch the next region before forceActive, logging, optional IGV
        // output or a caller-side change to this region's read list.
        let (mut region, reference, features) = iter.nextWithSources()?;
        if args.forceActive {
            region.setIsActive(true);
        }
        beforeApply(&region)?;
        apply(&mut region, reference, features)?;
        progress(region.getSpan());
    }
    Ok(())
}
