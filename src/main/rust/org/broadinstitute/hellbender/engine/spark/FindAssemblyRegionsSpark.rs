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
    positional_downsampler_native::PositionalDownsampler,
    readless_assembly_region::ReadlessAssemblyRegion,
    reference_context_native::ReferenceContext,
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::util::random::Random;
use std::{collections::BTreeMap, sync::Arc};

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
    let shardedRead = DownsampleableSparkReadShard::new(
        boundary,
        reads,
        sampler(header, random, args.maxReadsPerAlignmentStart)?,
    );
    getActivityProfileStatesFromReads(
        interval, shardedRead.iterator(), header, reference, features, evaluator,
    )
}
pub(crate) fn getActivityProfileStatesFromReads<'a, E: AssemblyRegionEvaluator<F>, F>(
    interval: &'a SimpleInterval,
    reads: impl Iterator<Item = HtsResult<&'a SAMRecord>> + 'a,
    header: &SAMFileHeader,
    reference: Option<&'a mut ReferenceContext>,
    features: Option<&'a mut F>,
    evaluator: &'a mut E,
) -> HtsResult<StateRange> {
    let activityProfileStateIter = ActivityProfileStateIterator::withReads(
        std::slice::from_ref(interval),
        reads,
        header,
        reference,
        features,
        evaluator,
    )?;
    StateRange::fromInterval(interval, activityProfileStateIter)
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

/// Single-reducer groupByKey for strict, shuffled assembly. The input
/// retains the shuffler's order, including any out-of-order chunks within
/// a contig. Only the final read join uses sequence-dictionary order.
pub(crate) fn getReadlessAssemblyRegionsByContig(
    ranges: impl IntoIterator<Item = HtsResult<StateRange>>,
    header: &Arc<SAMFileHeader>,
    args: &Args,
) -> HtsResult<BTreeMap<i32, Vec<ReadlessAssemblyRegion>>> {
    use crate::assembly_region_from_activity_profile_state_iterator::ActivityRegionBuffer;
    let mut groups = BTreeMap::new();
    for range in ranges {
        let range = range?;
        let index = header.getSequenceDictionary().getSequenceIndex(range.getContig());
        let group = groups.entry(index).or_insert_with(|| {
            ActivityRegionBuffer::new(
                Arc::clone(header), args.minAssemblyRegionSize, args.maxAssemblyRegionSize,
                args.assemblyRegionPadding, args.activeProbThreshold, args.maxProbPropagationDistance,
            ).map(|profile| (profile, Vec::new()))
        });
        // Discovery runs before filtering in Spark. Preserve any later
        // discovery failure even if filtering already failed for this key.
        if let Ok((profile, spans)) = group {
            let result: HtsResult<()> = StateRange::toIteratorActivityProfileState([range]).try_for_each(|state| {
                if let Some(ready) = profile.accept(state?)? {
                    spans.push(ReadlessAssemblyRegion::new(&ready)?);
                }
                Ok(())
            });
            if let Err(error) = result {
                *group = Err(error);
            }
        }
    }
    groups.into_iter().map(|(index, result)| {
        let (profile, mut spans) = result?;
        for ready in profile.intoPending()? {
            spans.push(ReadlessAssemblyRegion::new(&ready)?);
        }
        Ok((index, spans))
    }).collect()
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
    toAssemblyRegionFromReads(boundary, downsampled.iterator(), header, false)
}
pub(crate) fn toAssemblyRegionFromReads<'a>(
    boundary: &ReadlessAssemblyRegion,
    reads: impl Iterator<Item = HtsResult<&'a SAMRecord>>,
    header: Arc<SAMFileHeader>,
    positiveSpans: bool,
) -> HtsResult<AssemblyRegionWithReads<'a>> {
    let span = boundary.getInterval();
    let pad = boundary.getPaddedSpan();
    let extension = (span.getStart() - pad.getStart()).max(pad.getEnd() - span.getEnd());
    let mut region = AssemblyRegionWithReads::new(AssemblyRegion::newWithContexts(
        span.clone(),
        boundary.isActive(),
        extension,
        header,
    )?);
    // For a checked non-empty alignment, starting inside the padding
    // guarantees overlap. partitionReads checked the CIGAR end for every
    // earlier start. Avoid decoding the end again while retaining the
    // separate order check. Recomputed padding and contigs must agree.
    if positiveSpans && region.getPaddedSpan() == pad {
        for read in reads {
            let read = read?;
            if read.getReferenceName() == pad.getContig() && read.getAlignmentStart() <= pad.getEnd() {
                region.addOverlapping(read)?;
            } else {
                region.add(read)?;
            }
        }
    } else {
        region.addAll(reads)?;
    }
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
    getAssemblyRegionsFastFromReads(
        shard, reads.iterator(), header, reference, features, evaluator, args, trackPileups,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn getAssemblyRegionsFastFromReads<'a, E: AssemblyRegionEvaluator<F>, F>(
    shard: &'a ShardBoundary,
    reads: impl Iterator<Item = HtsResult<&'a SAMRecord>> + 'a,
    header: &'a Arc<SAMFileHeader>,
    reference: Option<&'a mut ReferenceContext>,
    features: Option<&'a mut F>,
    evaluator: &'a mut E,
    args: &'a Args,
    trackPileups: bool,
) -> HtsResult<crate::assembly_region_iterator::AssemblyRegionIterator<'a, &'a mut E, F>> {
    crate::assembly_region_iterator::AssemblyRegionIterator::withReads(
        std::slice::from_ref(shard.getInterval()),
        reads,
        header.clone(),
        reference,
        features,
        evaluator,
        args,
        trackPileups,
    )
}

/// A long preceding alignment can overlap the padded span across a gap of
/// shorter alignments. Stream just the overlapping records. The shared
/// generator is borrowed only while pulling, so a later annotation observes
/// exactly the draws already consumed by downsampling.
pub(crate) fn partitionReads<'a>(
    candidates: &'a [SAMRecord],
    start: i32,
    header: &'a SAMFileHeader,
    cap: i32,
    random: &'a std::cell::RefCell<Random>,
) -> HtsResult<impl Iterator<Item = HtsResult<&'a SAMRecord>> + 'a> {
    use crate::{
        positional_downsampler_native::shared::PositionalDownsampler,
        queryname_sam::sam_error,
        reads_downsampling_iterator_native::shared::ReadsDownsamplingIterator,
    };
    let overlap = candidates.iter().filter_map(move |r| {
        if r.getAlignmentStart() >= start {
            return Some(Ok(r));
        }
        match r.getAlignmentEnd() {
            Ok(end) => (end >= start).then_some(Ok(r)),
            Err(e) => Some(Err(sam_error(e))),
        }
    });
    let mut direct = Some(overlap);
    let mut sampled = if cap > 0 {
        let sampler = PositionalDownsampler::new(cap, header, false)?;
        Some(ReadsDownsamplingIterator::new(
            direct.take().unwrap(), sampler, &mut random.borrow_mut(),
        )?)
    } else {
        None
    };
    Ok(std::iter::from_fn(move || {
        if let Some(reads) = &mut sampled {
            reads.hasNext().then(|| reads.next(&mut random.borrow_mut()))
        } else {
            direct.as_mut()?.next()
        }
    }))
}
