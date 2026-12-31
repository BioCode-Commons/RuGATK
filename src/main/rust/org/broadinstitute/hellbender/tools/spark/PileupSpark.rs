//! Local PileupSpark, retaining the output partition layout.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    locus_walker_context::{ContextIterator, FeatureInput, LocusWalkerContext, PileupElement},
    locus_walker_spark::LocusWalkerSpark,
    reference_context_native::ReferenceContext,
    spark_sharder::{Groups, PartitionReadExtents, Ranges, SparkSharder},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
};

pub(crate) const ARGUMENTS: [Spec<'static>; 7] = [
    Spec::new("show-verbose", "verbose", true, false),
    Spec::new("metadata", "metadata", false, true),
    Spec::new("output-insert-length", "output-insert-length", true, false),
    Spec::new("num-reducers", "", false, false),
    Spec::new("max-depth-per-sample", "max-depth-per-sample", false, false),
    Spec::new("read-shard-size", "read-shard-size", false, false),
    Spec::new("shuffle", "shuffle", true, false),
];

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &[
        "MappedReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "WellformedReadFilter",
    ]
}

fn integer(args: &ParsedArguments, key: &str, default: i32) -> HtsResult<i32> {
    let Some(raw) = args.get(key) else {
        return Ok(default);
    };
    parseInt(&JStr::from_slice(&raw.encode_utf16().collect::<Vec<_>>())).map_err(|_|Failure(1,format!(
        "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
    )))
}

fn insertLengthOutput(line: &mut Vec<u8>, pileup: &[PileupElement]) -> io::Result<()> {
    for (index, p) in pileup.iter().enumerate() {
        line.push(if index == 0 { b' ' } else { b',' });
        write!(line, "{}", p.fragmentLength)?;
    }
    Ok(())
}

fn createVerboseOutput(line: &mut Vec<u8>, pileup: &[PileupElement]) -> io::Result<()> {
    write!(line, " {} ", pileup.iter().filter(|p| p.deletion).count())?;
    for (index, p) in pileup.iter().enumerate() {
        if index > 0 {
            line.push(b',');
        }
        let read = p
            .read
            .as_ref()
            .ok_or_else(|| io::Error::other("Missing verbose read data"))?;
        write!(
            line,
            "{}@{}@{}@{}",
            read.name, p.offset, read.length, read.mappingQuality
        )?;
    }
    Ok(())
}

fn getFeaturesString(
    context: &LocusWalkerContext,
    inputs: &mut [FeatureInput],
    features: &mut String,
) -> HtsResult<()> {
    features.clear();
    context.getFeatureContext(inputs, features)?;
    if !features.is_empty() {
        features.push(']');
    }
    Ok(())
}

fn pileupFunction(
    line: &mut Vec<u8>,
    ctx: LocusWalkerContext,
    features: &str,
    outputInsertLength: bool,
    showVerbose: bool,
) -> io::Result<()> {
    let basePileup = ctx.getAlignmentContext();
    line.clear();
    write!(
        line,
        "{} {} {} ",
        ctx.contig,
        ctx.start,
        char::from(ctx.getReferenceContext().unwrap_or(b'N'))
    )?;
    line.extend(basePileup.iter().map(|p| p.base));
    line.push(b' ');
    line.extend(basePileup.iter().map(|p| p.quality.wrapping_add(33)));
    // The empty metadata string still has a leading separator. Both
    // pileupFunction and TextOutputFormat append their own newline.
    line.push(b' ');
    line.extend_from_slice(features.as_bytes());
    if outputInsertLength {
        insertLengthOutput(line, basePileup)?;
    }
    if showVerbose {
        createVerboseOutput(line, basePileup)?;
    }
    line.extend_from_slice(b"\n\n");
    Ok(())
}

fn failure(e: io::Error) -> Failure {
    Failure(3, e.to_string())
}

// PileupSpark calls coalesce without a shuffle. All the cached partitions
// on a local Spark executor have the same preferred host, including empty
// partitions. The first member of a group need not be its lowest index.
struct CoalescedPartitions {
    owner: Vec<usize>,
    first: Vec<usize>,
    opened: Vec<bool>,
    tail: Option<std::path::PathBuf>,
}

impl CoalescedPartitions {
    fn coalesce(count: usize, reducers: usize) -> HtsResult<Self> {
        let k = count.min(reducers);
        let bound =
            i32::try_from(count).map_err(|_| Failure(3, "Too many Spark partitions".into()))?;
        let mut random = rupicard_jdk::java::util::random::Random::new(7919);
        let mut draw = |n: i32| {
            random
                .nextIntBounded(n)
                .map(|v| v as usize)
                .map_err(|_| Failure(3, "Invalid Spark partition bound".into()))
        };
        // DefaultPartitionCoalescer.setupGroups selects one partition per
        // distinct location, then draws the remaining seeds with replacement.
        let mut owner = vec![usize::MAX; count];
        let mut first = vec![usize::MAX; k];
        owner[0] = 0;
        first[0] = 0;
        for (g, slot) in first.iter_mut().enumerate().skip(1) {
            let i = draw(bound)?;
            if owner[i] == usize::MAX {
                owner[i] = g;
                *slot = i;
            }
        }
        // throwBalls fills any groups whose seed was already taken, in
        // physical partition order, before assigning the remaining work.
        let mut free = owner
            .iter_mut()
            .enumerate()
            .filter(|(_, v)| **v == usize::MAX);
        for (g, slot) in first.iter_mut().enumerate() {
            if *slot == usize::MAX {
                let (i, v) = free.next().ok_or("Missing Spark partition")?;
                *v = g;
                *slot = i;
            }
        }
        // With positive balanceSlack (floor(0.1 * count)), Spark's two
        // random choices cannot beat the least-loaded local group. Starting
        // at equal sizes, the first minimum advances cyclically. Below ten
        // splits, equal sizes instead favor the second random choice.
        let pending = owner.iter_mut().filter(|v| **v == usize::MAX);
        if count >= 10 {
            for (i, v) in pending.enumerate() {
                *v = i % k;
            }
        } else {
            let mut sizes = vec![1usize; k];
            for v in pending {
                let a = draw(k as i32)?;
                let b = draw(k as i32)?;
                let pick = if sizes[a] < sizes[b] { a } else { b };
                let least = (0..k)
                    .min_by_key(|&i| sizes[i])
                    .ok_or("Missing Spark partition group")?;
                *v = if sizes[pick] <= sizes[least] {
                    pick
                } else {
                    least
                };
                sizes[*v] += 1;
            }
        }
        let mut opened = vec![false; k];
        opened[0] = true;
        Ok(Self {
            owner,
            first,
            opened,
            tail: None,
        })
    }

    // Only a seed arriving after another nonempty member needs reordering.
    // Keep a single output stream open. An earlier member is appended after
    // the seed, without buffering an entire partition in memory.
    fn open(&mut self, index: usize, path: std::path::PathBuf) -> io::Result<File> {
        let g = self.owner[index];
        if !self.opened[g] {
            let file = File::create_new(path)?;
            self.opened[g] = true;
            return Ok(file);
        }
        if index == self.first[g] {
            let tail = path.with_extension("tail");
            fs::rename(&path, &tail)?;
            self.tail = Some(tail);
            File::create_new(path)
        } else {
            File::options().append(true).open(path)
        }
    }

    fn finish(&mut self, writer: &mut BufWriter<File>) -> io::Result<()> {
        writer.flush()?;
        if let Some(path) = &self.tail {
            let mut earlier = File::open(path)?;
            io::copy(&mut earlier, writer.get_mut())?;
            fs::remove_file(path)?;
            self.tail = None;
        }
        Ok(())
    }
}

use crate::non_checksum_local_file_system::OutputPermissions;
// GATKRead returns a null contig even for a positioned unmapped record.
// The first read in each split is validated during extent construction.
pub(crate) fn compareUnmapped(first: bool) -> Failure {
    if first {
        Failure(
            3,
            "java.lang.IllegalStateException: Contig not found in sequence dictionary: null".into(),
        )
    } else {
        Failure(3, "java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into())
    }
}

pub(crate) fn createOutput(
    args: &ParsedArguments,
    permissions: OutputPermissions,
) -> HtsResult<std::path::PathBuf> {
    let dest = HtsPath::new(args.get("output").ok_or("Missing output")?).map_err(user)?;
    let output = dest.toPath().map_err(user)?;
    if let Some(parent) = output.parent() {
        permissions.mkdirs(parent).map_err(failure)?;
    }
    if let Err(e) = permissions.mkdir(output) {
        if e.kind() == io::ErrorKind::AlreadyExists {
            let path = std::path::absolute(output).map_err(failure)?;
            return Err(Failure(3,format!("org.apache.hadoop.mapred.FileAlreadyExistsException: Output directory file:{} already exists",path.display())));
        }
        return Err(failure(e));
    }
    Ok(output.to_owned())
}

pub(crate) fn processAlignments(ctx: GATKSparkTool, args: &ParsedArguments) -> HtsResult<()> {
    processRows(ctx, args, OutputPermissions::PROCESS, None)
}

// Both walkers use the same partition ownership, shuffle and cleanup logic.
// The example maps records directly; only PileupSpark coalesces reducers.
pub(crate) fn processRows(
    ctx: GATKSparkTool,
    args: &ParsedArguments,
    permissions: OutputPermissions,
    mut format: Option<&mut dyn FnMut(&mut Vec<u8>, LocusWalkerContext<'_>) -> HtsResult<()>>,
) -> HtsResult<()> {
    let shardSize = integer(args, "read-shard-size", 10_000)?;
    let depth = integer(args, "max-depth-per-sample", 0)?;
    let reducers = if format.is_some() {
        0
    } else {
        integer(args, "num-reducers", 0)?
    };
    let walker = LocusWalkerSpark::new(args, shardSize, ctx.workers);
    if format.is_none() || depth <= 0 {
        walker.getDownsamplingInfo(depth)?;
    }
    let mut reads = ctx.reads.ok_or("Missing reads")?;
    crate::shard::validateSparseIntervals(
        ctx.intervals.as_deref(),
        reads.getHeader().getSequenceDictionary(),
        shardSize,
    )?;
    if reducers < 0 {
        return Err(Failure(3,format!("java.lang.IllegalArgumentException: requirement failed: Number of partitions ({reducers}) must be positive.")));
    }
    if ctx.javaSerializer && args.get("shuffle") != Some("true") {
        // SparkSharder collects a PartitionLocatable for every input split,
        // including empty splits. That class does not implement Serializable.
        return Err(Failure(3, "org.apache.spark.SparkException: Job aborted due to stage failure: non-serializable result: org.broadinstitute.hellbender.engine.spark.SparkSharder$PartitionLocatable".into()));
    }
    let mut metadata = args
        .values("metadata")
        .iter()
        .map(|raw| FeatureInput::new(raw))
        .collect::<HtsResult<Vec<_>>>()?;
    let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
    let sourceLength = input
        .toPath()
        .map_err(user)?
        .metadata()
        .map_err(user)?
        .len();
    let split = bamPartitionSplitSize(args)?;
    let (partition, partitions) = crate::reads_spark_source::ReadsSparkSource::bamPartitionLayout(
        sourceLength,
        split,
        args.get("use-nio") == Some("true"),
    );
    let shuffle = args.get("shuffle") == Some("true");
    let multiple = !shuffle && partitions > 1 && reducers != 1;
    if partitions > 1
        && (shuffle || multiple)
        && !input
            .toPath()
            .map_err(user)?
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("bam"))
    {
        return Err(Failure(69, "Unsupported PileupSpark split mode.".into()));
    }
    let mut coalesced = if multiple && reducers > 1 {
        Some(CoalescedPartitions::coalesce(
            partitions,
            reducers as usize,
        )?)
    } else {
        None
    };
    let showVerbose = args.get("show-verbose") == Some("true");
    let outputInsertLength = args.get("output-insert-length") == Some("true");
    let spec = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(user)?;
    let path = spec
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(user)?;
    let reference = path.map(ReferenceContext::new).transpose()?;
    let intervals = ctx.intervals.as_deref();
    let sharder = (shuffle || multiple).then(|| {
        SparkSharder::new(
            intervals,
            reads.getHeader().getSequenceDictionary(),
            shardSize,
        )
    });
    let mut groups = shuffle.then(|| Groups::withPartitions(partitions));
    let mut extents = multiple.then(|| {
        PartitionReadExtents::new(
            reads.getHeader().getSequenceDictionary(),
            partition,
            partitions,
            shardSize,
        )
    });
    if multiple {
        reads.includeFileSource()?;
    }
    let mut ranges = Ranges::default();
    let mut contexts = ContextIterator::new(
        reads.getHeader(),
        intervals,
        reference,
        showVerbose,
        (!shuffle).then_some(shardSize),
    )?;
    let dest = createOutput(args, permissions)?;
    let output = dest.as_path();
    let part = output.join("part-00000");
    let path = if shuffle {
        output.join("_temporary")
    } else {
        part.clone()
    };
    let mut writer =
        BufWriter::with_capacity(128 * 1024, permissions.createNew(&path).map_err(failure)?);
    let mut line = Vec::new();
    let mut features = String::new();
    let mut seen = false;
    let partPath = |n: usize| output.join(format!("part-{n:05}"));
    let mut active = 0usize;
    let mut previous: Option<crate::simple_interval::SimpleInterval> = None;
    let check_contigs = format.is_some() && !shuffle;
    let mut previous_part = None;
    let mut emit = |context: LocusWalkerContext, plan: &mut Option<PartitionReadExtents>| {
        let (contig, start) = (context.contig, context.start);
        if let Some(write) = format.as_mut() {
            write(&mut line, context)?;
        } else {
            getFeaturesString(&context, &mut metadata, &mut features)?;
            pileupFunction(
                &mut line,
                context,
                &features,
                outputInsertLength,
                showVerbose,
            )
            .map_err(failure)?;
        }
        if let Some(map) = &sharder {
            if let Some(plan) = plan {
                if previous
                    .as_ref()
                    .is_none_or(|r| r.getContig() != contig || r.getEnd() < start)
                {
                    let interval = map.interval(contig, start)?;
                    let next = plan.getPartitionIndex(&interval)?;
                    if let Some(layout) = &mut coalesced {
                        if next != active {
                            layout.finish(&mut writer).map_err(failure)?;
                            let file = layout
                                .open(next, partPath(layout.owner[next]))
                                .map_err(failure)?;
                            writer = BufWriter::with_capacity(128 * 1024, file);
                            active = next;
                        }
                    } else {
                        while active < next {
                            writer.flush().map_err(failure)?;
                            writer = BufWriter::with_capacity(
                                128 * 1024,
                                permissions
                                    .createNew(partPath(active + 1))
                                    .map_err(failure)?,
                            );
                            active += 1;
                        }
                    }
                    previous = Some(interval);
                }
            } else {
                map.record(&mut ranges, contig, start, line.len())?;
            }
        }
        writer.write_all(&line).map_err(failure)
    };
    let mut sampler = (depth > 0).then(|| {
        crate::read_state_manager_native::ReadStateManager::new(contexts.sampleCount(), depth)
    });
    let result = reads
        .forEachOwnedRead(ctx.filters, intervals, ctx.unmapped, |read| {
            if check_contigs {
                let owner = crate::reads_spark_source::ReadsSparkSource::bamPartitionIndex(
                    &read, partition, partitions,
                )?;
                if !crate::read_walker_native::mapped(&read) {
                    return Err(compareUnmapped(previous_part != Some(owner)));
                }
                previous_part = Some(owner);
            }
            seen = true;
            if let (Some(map), Some(keys)) = (&sharder, &mut groups) {
                map.groupByKey(keys, &read)?;
            }
            if let Some(plan) = &mut extents {
                plan.computePartitionReadExtents(&read)?;
            }
            match &mut sampler {
                Some(s) => s.submitRead(read, &mut contexts, &mut |ctx| emit(ctx, &mut extents)),
                None => contexts.addRead(&read, &mut |ctx| emit(ctx, &mut extents)),
            }
        })
        .and_then(|()| match &mut sampler {
            Some(s) => s.collectPendingReads(&mut contexts, &mut |ctx| emit(ctx, &mut extents)),
            None => Ok(()),
        })
        .and_then(|()| contexts.finish(&mut |ctx| emit(ctx, &mut extents)))
        .and_then(|()| match &mut coalesced {
            Some(layout) => layout.finish(&mut writer).map_err(failure),
            None => writer.flush().map_err(failure),
        });
    drop(writer);
    if let Err(e) = result {
        let _ = fs::remove_file(&path);
        if let Some(layout) = coalesced {
            if let Some(tail) = layout.tail {
                let _ = fs::remove_file(tail);
            }
            for (n, opened) in layout.opened.into_iter().enumerate() {
                if opened {
                    let _ = fs::remove_file(partPath(n));
                }
            }
        } else {
            for n in 1..=active {
                let _ = fs::remove_file(partPath(n));
            }
        }
        return Err(e);
    }
    // The non-shuffle SparkSharder cannot place nonempty intervals
    // when every input record was filtered out before partitioning. The
    // failing index targets the parent RDD, before reducer coalescing.
    if !shuffle && !seen && intervals.is_none_or(|regions| !regions.is_empty()) {
        let _ = fs::remove_file(&part);
        let _ = fs::remove_dir(output);
        return Err(Failure(
            3,
            format!("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {partitions}"),
        ));
    }
    for input in metadata {
        input.close()?;
    }
    if let Some(layout) = coalesced {
        for (n, opened) in layout.opened.into_iter().enumerate() {
            if !opened {
                permissions.createNew(partPath(n)).map_err(failure)?;
            }
        }
    } else if multiple {
        for n in active + 1..partitions {
            permissions.createNew(partPath(n)).map_err(failure)?;
        }
    }
    if let Some(groups) = groups {
        let input = File::open(&path).map_err(failure)?;
        let outputs = if reducers == 0 {
            partitions
        } else {
            partitions.min(reducers as usize)
        };
        let mut created = 0;
        let result = SparkSharder::shard(groups, ranges, input, outputs, |n| {
            let file = permissions.createNew(partPath(n))?;
            created += 1;
            Ok(BufWriter::new(file))
        });
        fs::remove_file(path).map_err(failure)?;
        if let Err(e) = result {
            for n in 0..created {
                let _ = fs::remove_file(partPath(n));
            }
            return Err(failure(e));
        }
    }
    permissions
        .createNew(output.join("_SUCCESS"))
        .map_err(failure)?;
    Ok(())
}
