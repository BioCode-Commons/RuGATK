//! GATK 4.7 FindAssemblyRegionsSpark partition functions. The caller
//! supplies the original shard order, grouping and invocation-scoped random
//! stream; no cluster scheduler or replacement shuffle is started here.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state_iterator::ActivityProfileStateIterator,
    activity_profile_state_range::ActivityProfileStateRange as StateRange,
    assembly_region::{AssemblyRegion, AssemblyRegionWithReads},
    assembly_region_argument_collection::AssemblyRegionArgumentCollection as Args,
    assembly_region_evaluator::AssemblyRegionEvaluator,
    assembly_region_from_activity_profile_state_iterator::AssemblyRegionFromActivityProfileStateIterator,
    assembly_region_walker_context::AssemblyRegionWalkerContext,
    downsampleable_spark_read_shard::DownsampleableSparkReadShard,
    failure::HtsResult,
    multi_interval_shard::MultiIntervalShard,
    positional_downsampler_native::PositionalDownsampler,
    readless_assembly_region::ReadlessAssemblyRegion,
    reference_context_native::ReferenceContext,
    shard_boundary::ShardBoundary,
    shard_to_multi_interval_shard_adapter::ShardToMultiIntervalShardAdapter,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::util::random::Random;
use std::sync::Arc;

fn sampler<'a>(
    header: &'a SAMFileHeader,
    random: &'a mut Random,
    cap: i32,
) -> HtsResult<Option<PositionalDownsampler<'a>>> {
    (cap > 0)
        .then(|| PositionalDownsampler::new(cap, header, random))
        .transpose()
}
/// One map operation, with the same evaluator reused throughout the partition.
pub fn getActivityProfileStatesFunction<E: AssemblyRegionEvaluator<F>, F>(
    interval: &SimpleInterval,
    paddedSpan: &SimpleInterval,
    reads: &[SAMRecord],
    header: &SAMFileHeader,
    reference: Option<&mut ReferenceContext>,
    features: Option<&mut F>,
    evaluator: &mut E,
    args: &Args,
    random: &mut Random,
) -> HtsResult<StateRange> {
    let boundary = ShardBoundary::new(interval.clone(), paddedSpan.clone())?;
    let metadata = ShardToMultiIntervalShardAdapter::new(boundary.clone().createShard(reads));
    let shardedRead = DownsampleableSparkReadShard::new(
        boundary,
        reads,
        sampler(header, random, args.maxReadsPerAlignmentStart)?,
    );
    let activityProfileStateIter = ActivityProfileStateIterator::withReads(
        metadata.getIntervals(),
        shardedRead.iterator(),
        header,
        reference,
        features,
        evaluator,
    )?;
    StateRange::new(&metadata, activityProfileStateIter)
}
pub fn getReadlessAssemblyRegionsFunction(
    ranges: impl IntoIterator<Item = StateRange>,
    header: Arc<SAMFileHeader>,
    args: &Args,
) -> HtsResult<impl Iterator<Item = HtsResult<ReadlessAssemblyRegion>>> {
    let it = AssemblyRegionFromActivityProfileStateIterator::new(
        StateRange::toIteratorActivityProfileState(ranges),
        header,
        args.minAssemblyRegionSize,
        args.maxAssemblyRegionSize,
        args.assemblyRegionPadding,
        args.activeProbThreshold,
        args.maxProbPropagationDistance,
    )?;
    Ok(it.map(|r| ReadlessAssemblyRegion::new(&r?)))
}
/// Reads are the exact padded overlap join for the supplied region. They
/// are not filtered a second time here: AssemblyRegion.add enforces overlap.
pub fn toAssemblyRegion<'a>(
    boundary: &ReadlessAssemblyRegion,
    reads: &'a [SAMRecord],
    header: Arc<SAMFileHeader>,
    readsDownsampler: Option<PositionalDownsampler<'a>>,
) -> HtsResult<AssemblyRegionWithReads<'a>> {
    let span = boundary.getInterval();
    let pad = boundary.getPaddedSpan();
    let downsampled = DownsampleableSparkReadShard::new(
        ShardBoundary::new(span.clone(), pad.clone())?,
        reads,
        readsDownsampler,
    );
    let extension = (span.getStart() - pad.getStart()).max(pad.getEnd() - span.getEnd());
    let mut region = AssemblyRegionWithReads::new(AssemblyRegion::newWithContexts(
        span.clone(),
        boundary.isActive(),
        extension,
        header,
    )?);
    region.addAll(downsampled.iterator())?;
    Ok(region)
}
pub fn getAssemblyRegionWalkerContextFunction<'a, 'r, F>(
    region: AssemblyRegionWithReads<'a>,
    reference: Option<&'r mut ReferenceContext>,
    features: Option<&'r mut F>,
) -> AssemblyRegionWalkerContext<'a, 'r, F> {
    AssemblyRegionWalkerContext::new(region, reference, features)
}

/// The same evaluator and random stream are reused by the caller for all
/// shards in the partition. Sharding has already selected the padded reads.
#[allow(clippy::too_many_arguments)]
pub fn getAssemblyRegionsFunctionFast<'a, E: AssemblyRegionEvaluator<F>, F>(
    shard: &'a ShardBoundary,
    reads: &'a [SAMRecord],
    header: &'a Arc<SAMFileHeader>,
    reference: Option<&'a mut ReferenceContext>,
    features: Option<&'a mut F>,
    evaluator: &'a mut E,
    args: &'a Args,
    random: &'a mut Random,
    trackPileups: bool,
) -> HtsResult<crate::assembly_region_iterator::AssemblyRegionIterator<'a, &'a mut E, F>> {
    let sampler = sampler(header, random, args.maxReadsPerAlignmentStart)?;
    let reads = DownsampleableSparkReadShard::new(shard.clone(), reads, sampler);
    crate::assembly_region_iterator::AssemblyRegionIterator::withReads(
        std::slice::from_ref(shard.getInterval()),
        reads.iterator(),
        header.clone(),
        reference,
        features,
        evaluator,
        args,
        trackPileups,
    )
}
