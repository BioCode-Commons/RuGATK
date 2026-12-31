//! Run the Spark fast and strict algorithms with indexed, padded shard reads.
use super::{
    assembly::{emit, AllActive, FILTERS},
    user, FeatureDataSource, HtsResult, ParsedArguments,
};
use crate::{
    assembly_region_argument_collection::{integer, AssemblyRegionArgumentCollection},
    assembly_region_walker_native::readsForShard,
    assembly_region_walker_spark::AssemblyRegionWalkerSpark,
    failure::Failure,
    find_assembly_regions_spark as regions,
    gatk_path::GATKPath,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    non_checksum_local_file_system::OutputPermissions,
    positional_downsampler_native::PositionalDownsampler,
    read_walker_native::{
        mapped, read_filter::ReadFilter, sam::spark_filters, ReadsPathDataSource,
    },
    readless_assembly_region::ReadlessAssemblyRegion,
    reads_spark_source::ReadsSparkSource,
    reference_context_native::ReferenceContext,
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
    spark_sharder::Groups,
    variant_walker_base_native::writerError,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::{
    collections::BTreeMap,
    fs,
    io::{BufWriter, Write},
};
enum Task {
    Fast(ShardBoundary),
    Strict(ReadlessAssemblyRegion),
}
impl Task {
    fn key(&self) -> &ShardBoundary {
        match self {
            Self::Fast(b) => b,
            Self::Strict(b) => b,
        }
    }
}
pub(super) fn run(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    variants: &mut [FeatureDataSource],
    permissions: OutputPermissions,
) -> HtsResult<()> {
    let mut plan = AssemblyRegionWalkerSpark::default();
    plan.assemblyRegionArgs = AssemblyRegionArgumentCollection::fromArguments(args)?;
    plan.shardingArgs.readShardSize =
        integer(args, "read-shard-size", plan.shardingArgs.readShardSize)?;
    plan.shardingArgs.readShardPadding = integer(
        args,
        "read-shard-padding",
        plan.shardingArgs.readShardPadding,
    )?;
    plan.shuffle = args.get("shuffle") == Some("true");
    plan.strict = args.get("strict") == Some("true");
    let mut reads = ctx.reads.ok_or("Missing reads")?;
    let header = reads.sharedHeader();
    let dict = header.getSequenceDictionary();
    let path = GATKPath::fromArguments(args, "reference")?.ok_or("Missing reference")?;
    let path = path.toPath()?;
    let mut reference = ReferenceContext::new(path)?;
    let padded =
        plan.editIntervals(ctx.intervals.as_deref(), reference.getSequenceDictionary()?)?;
    let bytes = GATKPath::fromArguments(args, "input")?
        .ok_or("Missing input")?
        .toPath()?
        .metadata()
        .map_err(user)?
        .len();
    let (split, parts) = ReadsSparkSource::bamPartitionLayout(
        bytes,
        bamPartitionSplitSize(args)?,
        args.get("use-nio") == Some("true"),
    );
    if parts > 1 {
        reads.includeFileSource()?;
    }
    let mut starts = Vec::<(usize, i32, i32)>::new();
    let mut groups = Groups::withPartitions(parts);
    let shards = plan.intervalShards();
    let coord = |i: &SimpleInterval| dict.getSequenceIndex(i.getContig());
    let end = |i: &SimpleInterval| (coord(i), i.getEnd());
    let start = |i: &SimpleInterval| (coord(i), i.getStart());
    // Keep only split positions and shuffle keys for the first pass.
    reads.forEachRead(ctx.filters, Some(&padded), ctx.unmapped, |read| {
        if !mapped(read) {
            return Ok(());
        }
        let p = ReadsSparkSource::bamPartitionIndex(read, split, parts)?;
        let c = dict.getSequenceIndex(read.getReferenceName());
        let pos = read.getAlignmentStart();
        if starts.last().is_none_or(|v| v.0 != p) {
            starts.push((p, c, pos));
        }
        if plan.shuffle {
            let stop = read.getAlignmentEnd().map_err(user)?;
            let i = shards.partition_point(|b| end(b.getPaddedSpan()) < (c, pos));
            let mut keys = rupicard_jdk::java::util::hash_set::HashSet::new();
            let unsupported = || Failure(69, "Unsupported JDK overlap set".into());
            for key in &shards[i..] {
                if start(key.getPaddedSpan()) > (c, stop) {
                    break;
                }
                keys.add(key.clone().paddedShardBoundary())
                    .map_err(|_| unsupported())?;
            }
            for k in keys.iter().map_err(|_| unsupported())? {
                groups.insert(k.clone());
            }
        }
        Ok(())
    })?;
    if !plan.shuffle && starts.is_empty() && !shards.is_empty() {
        return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {parts}")));
    }
    let owner = |key: &ShardBoundary| {
        let q = key.getPaddedSpan();
        if starts.first().is_some_and(|&(_, c, p)| end(q) < (c, p)) {
            return 0;
        }
        let n = starts
            .iter()
            .skip(1)
            .take_while(|&&(_, c, p)| {
                (c, p.saturating_add(plan.shardingArgs.readShardSize)) < start(q)
            })
            .count();
        starts.get(n).map_or(0, |s| s.0)
    };
    let keys = if plan.shuffle {
        groups.boundaries().collect::<Vec<_>>()
    } else {
        shards.to_vec()
    };
    let options = &plan.assemblyRegionArgs;
    let mut random = crate::utils::newRandomGenerator();
    let mut source = ReadsPathDataSource::open(args, Some(path), false)?;
    let dir = crate::pileup_spark::createOutput(args, permissions)?;
    let part = |n: usize| dir.join(format!("part-{n:05}"));
    let mut created = 0usize;
    let result = (|| -> HtsResult<()> {
        let mut predicates = spark_filters(args, FILTERS)?;
        let mut filter = ReadFilter::fromList(&mut predicates, dict)?;
        let mut load = |key: &ShardBoundary| -> HtsResult<Vec<SAMRecord>> {
            let q = key.getPaddedSpan();
            let mut selected = Vec::new();
            for row in readsForShard(&mut source, &header, std::slice::from_ref(q))? {
                let r = row?;
                if !filter.test(&r)? || !mapped(&r) {
                    continue;
                }
                // The strict refill may extend beyond the original read windows.
                let c = dict.getSequenceIndex(r.getReferenceName());
                let i = padded.partition_point(|s| end(s) < (c, r.getAlignmentStart()));
                if let Some(s) = padded.get(i) {
                    if start(s) <= (c, r.getAlignmentEnd().map_err(user)?) {
                        selected.push(r);
                    }
                }
            }
            Ok(selected)
        };
        let mut partitions: Vec<Vec<Task>> = (0..parts).map(|_| Vec::new()).collect();
        if plan.strict {
            // Smooth a contig's activity as a single stream, then refill the resulting regions.
            let mut by_contig = BTreeMap::<i32, Vec<ShardBoundary>>::new();
            for key in keys {
                by_contig
                    .entry(coord(key.getInterval()))
                    .or_default()
                    .push(key);
            }
            for bounds in by_contig.into_values() {
                let mut status = Ok(());
                let ranges = bounds.into_iter().map_while(|key| {
                    match load(&key).and_then(|batch| {
                        regions::getActivityProfileStatesFunction(
                            key.getInterval(),
                            key.getPaddedSpan(),
                            &batch,
                            &header,
                            None,
                            None,
                            &mut AllActive,
                            options,
                            &mut random,
                        )
                    }) {
                        Ok(states) => Some(states),
                        Err(e) => {
                            status = Err(e);
                            None
                        }
                    }
                });
                for boundary in
                    regions::getReadlessAssemblyRegionsFunction(ranges, header.clone(), options)?
                {
                    let b = boundary?;
                    partitions[owner(&b)].push(Task::Strict(b));
                }
                status?;
            }
            for tasks in &mut partitions {
                tasks.sort_by_key(|t| {
                    let s = t.key().getPaddedSpan();
                    (start(s), s.getEnd())
                });
            }
        } else {
            for key in keys {
                let p = if plan.shuffle {
                    i64::from(key.hashCode()).rem_euclid(parts as i64) as usize
                } else {
                    owner(&key)
                };
                partitions[p].push(Task::Fast(key));
            }
        }
        for (p, tasks) in partitions.into_iter().enumerate() {
            let mut writer = BufWriter::new(permissions.createNew(part(p)).map_err(writerError)?);
            created += 1;
            for task in tasks {
                let batch = load(task.key())?;
                match task {
                    Task::Fast(key) => {
                        let mut evaluator = AllActive;
                        let mut regions = regions::getAssemblyRegionsFunctionFast(
                            &key,
                            &batch,
                            &header,
                            None,
                            None,
                            &mut evaluator,
                            options,
                            &mut random,
                            false,
                        )?;
                        while regions.hasNext() {
                            let r = regions.tryNext()?;
                            emit(
                                &mut writer,
                                &r,
                                r.isActive(),
                                &mut reference,
                                variants,
                                true,
                            )?;
                        }
                    }
                    Task::Strict(boundary) => {
                        let cap = options.maxReadsPerAlignmentStart;
                        let sampler = (cap > 0)
                            .then(|| PositionalDownsampler::new(cap, &header, &mut random))
                            .transpose()?;
                        let r =
                            regions::toAssemblyRegion(&boundary, &batch, header.clone(), sampler)?;
                        emit(
                            &mut writer,
                            &r,
                            r.isActive(),
                            &mut reference,
                            variants,
                            true,
                        )?;
                    }
                }
            }
            writer.flush().map_err(writerError)?;
        }
        Ok(())
    })()
    .and(reference.close())
    .and(source.close())
    .and_then(|()| {
        permissions
            .createNew(dir.join("_SUCCESS"))
            .map(|_| ())
            .map_err(writerError)
    });
    if result.is_err() {
        for p in 0..created {
            let _ = fs::remove_file(part(p));
        }
        let _ = fs::remove_dir(&dir);
    }
    result
}
