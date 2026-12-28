//! Local execution of SparkSharder with ordered or shuffled intervals.
//! Spark groupByKey iterates an AppendOnlyMap in bucket order. Record
//! the shard keys while scanning reads and replay the corresponding
//! text ranges, so the complete pileup need not be retained in memory.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    range_partition_coalescer::RangePartitionCoalescer,
    read_walker_native::mapped,
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceDictionary};
use rupicard_jdk::java::util::hash_set::HashSet;
use std::{
    collections::{HashMap, VecDeque},
    io::{self, Read, Seek, SeekFrom, Write},
};

// Spark uses Guava murmur3_32().hashInt(key.hashCode()).asInt().
fn rehash(input: i32) -> u32 {
    let key = (input as u32)
        .wrapping_mul(0xcc9e2d51)
        .rotate_left(15)
        .wrapping_mul(0x1b873593);
    let mut h = key.rotate_left(13).wrapping_mul(5).wrapping_add(0xe6546b64) ^ 4;
    h = (h ^ (h >> 16)).wrapping_mul(0x85ebca6b);
    h = (h ^ (h >> 13)).wrapping_mul(0xc2b2ae35);
    h ^ (h >> 16)
}

struct AppendOnlyMap<K = ShardBoundary> {
    slots: Vec<Option<K>>,
    size: usize,
}

impl<K: Clone + Eq> AppendOnlyMap<K> {
    fn new() -> Self {
        Self {
            slots: vec![None; 64],
            size: 0,
        }
    }
}

impl AppendOnlyMap<ShardBoundary> {
    // Some overlap-tree nodes hold several keys for an identical padded
    // interval. If every new key would take a distinct vacant slot in the
    // current table and no resize can occur, any order of that set produces
    // exactly the same Spark iterator. Existing occupied slots are immutable.
    fn independentInsertions(&self, keys: &[ShardBoundary]) -> bool {
        if (self.size + keys.len()) * 10 > self.slots.len() * 7 {
            return false;
        }
        let mut positions = Vec::with_capacity(keys.len());
        for key in keys {
            let slot = self.position(key, key.hashCode());
            if self.slots[slot].is_none() {
                positions.push(slot);
            }
        }
        positions.sort_unstable();
        !positions.windows(2).any(|p| p[0] == p[1])
    }
}

impl<K: Clone + Eq> AppendOnlyMap<K> {
    fn position(&self, key: &K, hash: i32) -> usize {
        let mask = self.slots.len() - 1;
        let mut position = rehash(hash) as usize & mask;
        let mut step = 1;
        while let Some(previous) = &self.slots[position] {
            if previous == key {
                break;
            }
            position = (position + step) & mask;
            step += 1;
        }
        position
    }

    fn insert(&mut self, key: K, hash: fn(&K) -> i32) {
        let position = self.position(&key, hash(&key));
        if self.slots[position].is_some() {
            return;
        }
        self.slots[position] = Some(key);
        self.size += 1;
        if self.size * 10 > self.slots.len() * 7 {
            let capacity = self.slots.len() * 2;
            let old = std::mem::replace(&mut self.slots, vec![None; capacity]);
            self.size = 0;
            for key in old.into_iter().flatten() {
                self.insert(key, hash);
            }
        }
    }
}

/// Replay a no-spill groupByKey collect in Spark partition and bucket order.
/// Input keys have already been grouped by their full equality relation.
/// Carry indices through the map so two unequal keys with identical Java
/// hashes remain distinct, and the values themselves need no Clone bound.
pub(crate) fn collectGrouped<T>(
    groups: Vec<T>,
    partitions: std::num::NonZeroUsize,
    hashCode: impl Fn(&T) -> i32,
) -> Vec<T> {
    if groups.len() < 2 {
        return groups;
    }
    let mut maps = std::collections::BTreeMap::new();
    for (index, item) in groups.iter().enumerate() {
        let hash = hashCode(item);
        let partition = i64::from(hash).rem_euclid(partitions.get() as i64);
        maps.entry(partition)
            .or_insert_with(AppendOnlyMap::new)
            .insert((index, hash), |item| item.1);
    }
    let mut source: Vec<_> = groups.into_iter().map(Some).collect();
    maps.into_values()
        .flat_map(|map| map.slots)
        .flatten()
        .map(|(index, _)| source[index].take().expect("one index per group"))
        .collect()
}

pub(crate) struct SparkSharder {
    intervals: HashMap<String, Vec<(i32, i32)>>,
    size: i32,
}

// computePartitionReadExtents takes the first surviving record from
// each nonempty partition. Preserve its physical index across empty
// partitions. A partition extends through the next split point plus
// maxLocatableLength, so a shard can overlap more than one partition.
pub(crate) struct PartitionReadExtents {
    split: u64,
    count: usize,
    maxLocatableLength: i32,
    contigs: HashMap<String, i32>,
    splitPoints: VecDeque<(usize, i32, i32)>,
    coalescer: RangePartitionCoalescer,
    shardEnd: Option<(i32, i32)>,
}

impl PartitionReadExtents {
    pub(crate) fn new(
        dict: &SAMSequenceDictionary,
        split: u64,
        count: usize,
        maxLocatableLength: i32,
    ) -> Self {
        let contigs = dict
            .getSequences()
            .iter()
            .enumerate()
            .filter_map(|(i, r)| r.getSequenceName().map(|name| (name.to_owned(), i as i32)))
            .collect();
        Self {
            split,
            count,
            maxLocatableLength,
            contigs,
            splitPoints: VecDeque::new(),
            coalescer: RangePartitionCoalescer::new(count),
            shardEnd: None,
        }
    }

    pub(crate) fn computePartitionReadExtents(&mut self, read: &SAMRecord) -> HtsResult<()> {
        if !mapped(read) {
            return Ok(());
        }
        let index = crate::reads_spark_source::ReadsSparkSource::bamPartitionIndex(
            read, self.split, self.count,
        )?;
        if self
            .splitPoints
            .back()
            .is_none_or(|&(prev, _, _)| prev != index)
        {
            let contig = *self
                .contigs
                .get(read.getReferenceName())
                .ok_or("Contig missing from dictionary")?;
            let start = read.getAlignmentStart();
            // A later split can still contribute to a shard already being
            // written. Extend the active range without reopening that split.
            if self.shardEnd.is_some_and(|end| (contig, start) <= end) {
                if let Some(&(owner, _, _)) = self.splitPoints.front() {
                    self.coalescer.coalesce(self.count, owner, index)?;
                }
            }
            self.splitPoints.push_back((index, contig, start));
        }
        Ok(())
    }

    // Loci with output are guaranteed to have an overlapping read. The
    // first partition whose extended end reaches this shard is its owner.
    pub(crate) fn getPartitionIndex(&mut self, interval: &SimpleInterval) -> HtsResult<usize> {
        let contig = *self
            .contigs
            .get(interval.getContig())
            .ok_or("Missing shard contig")?;
        // SparkSharder.joinOverlapping indexes each shard by its first and
        // last intersecting extent. Both readers and shards advance in order.
        // An expired extent cannot overlap another shard. Each split point
        // enters and leaves this queue at most once.
        while self.splitPoints.get(1).is_some_and(|&(_, next, start)| {
            next < contig
                || next == contig
                    && start.saturating_add(self.maxLocatableLength) < interval.getStart()
        }) {
            self.splitPoints.pop_front();
        }
        let end = (contig, interval.getEnd());
        let first = self
            .splitPoints
            .front()
            .ok_or("Missing split point for shard")?
            .0;
        // The read which caused the previous loci to be emitted can belong
        // to the next shard. Do not include that partition prematurely.
        let last = self
            .splitPoints
            .iter()
            .rev()
            .find(|&&(_, next, start)| (next, start) <= end)
            .ok_or("Missing partition overlap for shard")?
            .0;
        self.shardEnd = Some(end);
        let group = self.coalescer.coalesce(self.count, first, last)?;
        Ok(*group.start())
    }
}

/// Inclusive parent ranges can overlap, but every assembly shard belongs
/// to exactly one output task. Store offsets into the shared input instead
/// of copying any records or materializing the empty Spark partitions.
pub(crate) struct AssemblyTask {
    pub(crate) owner: usize,
    pub(crate) reads: std::ops::Range<usize>,
    pub(crate) shards: std::ops::Range<usize>,
}

impl AssemblyTask {
    pub(crate) fn sameInput(&self, other: &Self) -> bool {
        self.owner == other.owner && self.reads == other.reads
    }
}

#[derive(Default)]
pub(crate) struct AssemblyLayout {
    pub(crate) tasks: Vec<AssemblyTask>,
    pub(crate) strictPoints: Option<AssemblySplitPoints>,
    pub(crate) randomOwner: Option<usize>,
}

pub(crate) struct AssemblySplitPoints {
    partitions: usize,
    records: usize,
    points: Vec<SplitPoint>,
}

struct SplitPoint {
    partition: usize,
    record: usize,
    start: (i32, i32),
    extended: (i32, i32),
}

pub(crate) struct OrderedAssemblyShards<'a> {
    dictionary: &'a SAMSequenceDictionary,
    shards: &'a [ShardBoundary],
    splitSize: u64,
    partitions: usize,
    maxLocatableLength: i32,
    firstEnd: (i32, i32),
    lastStart: (i32, i32),
    lastEnd: (i32, i32),
    points: Vec<SplitPoint>,
    cap: usize,
    overflow: Option<(usize, usize)>,
    multiple: bool,
}

impl<'a> OrderedAssemblyShards<'a> {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        dictionary: &'a SAMSequenceDictionary, shards: &'a [ShardBoundary],
        splitSize: u64, partitions: usize, maxLocatableLength: i32,
        maxReadsPerAlignmentStart: i32, multiple: bool,
    ) -> HtsResult<Self> {
        let Some(first) = shards.first() else {
            return Err(Failure(69, "No assembly shards in the split BAM traversal".into()));
        };
        let firstEnd = (
            dictionary.getSequenceIndex(first.getContig()), first.getPaddedSpan().getEnd(),
        );
        let last = shards.last().ok_or("Missing last assembly shard")?;
        let index = dictionary.getSequenceIndex(last.getContig());
        let lastStart = (index, last.getPaddedSpan().getStart());
        let lastEnd = (index, last.getPaddedSpan().getEnd());
        Ok(Self {
            dictionary, shards, splitSize, partitions, firstEnd, lastStart, lastEnd,
            maxLocatableLength, points: Vec::new(), multiple,
            cap: maxReadsPerAlignmentStart.max(0) as usize, overflow: None,
        })
    }

    pub(crate) fn accept(&mut self, read: &mut SAMRecord, preceding: &[SAMRecord]) -> HtsResult<()> {
        let partition = crate::reads_spark_source::ReadsSparkSource::bamPartitionIndex(
            read, self.splitSize, self.partitions,
        )?;
        read.setFileSource(None);
        let record = preceding.len();
        // ReservoirDownsampler draws only after cap records with the same
        // coordinate. Remember the bounds of all possible overflow records,
        // including records on opposite sides of a physical split.
        if self.cap > 0 && record >= self.cap {
            let prev = &preceding[record - self.cap];
            if prev.getAlignmentStart() == read.getAlignmentStart()
                && prev.getReferenceName() == read.getReferenceName()
            {
                self.overflow.get_or_insert((record, record)).1 = record;
            }
        }
        if self.points.last().is_some_and(|prev| prev.partition == partition) {
            return Ok(());
        }
        let index = SparkSharder::splitContig(read, self.dictionary)?;
        let start = (index, read.getAlignmentStart());
        if start > self.lastEnd {
            return Err(Failure(69, "BAM split outside the requested assembly spans".into()));
        }
        let mut extended = start;
        if let Some(previous) = self.points.last() {
            extended.1 = start.1.checked_add(self.maxLocatableLength)
                .ok_or_else(|| Failure(69, "Overflow in Spark read extent".into()))?;
            if partition < previous.partition || start < previous.start {
                return Err(Failure(69, "Unordered BAM partition split points".into()));
            }
            if !self.multiple && extended < self.lastStart {
                return Err(Failure(69, "Multiple assembly tasks require explicit target intervals".into()));
            }
        } else if !self.multiple && partition > 0 && self.firstEnd < start {
            return Err(Failure(69, "Empty leading BAM partition owns assembly shards".into()));
        }
        self.points.push(SplitPoint { partition, record, start, extended });
        Ok(())
    }

    pub(crate) fn finish(
        self, records: usize, strictHeader: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<AssemblyLayout> {
        let points = AssemblySplitPoints {
            partitions: self.partitions, records, points: self.points,
        };
        let tasks = points.assign(
            self.dictionary, self.shards.iter().map(ShardBoundary::getPaddedSpan),
        )?;
        if let Some(header) = strictHeader {
            // Only one map task may contribute ranges for a contig. Spark
            // does not specify the value order across different maps.
            if tasks.windows(2).any(|pair| {
                self.shards[pair[0].shards.end - 1].getContig()
                    == self.shards[pair[1].shards.start].getContig()
            }) {
                return Err(Failure(69, "Strict contig ranges cross Spark map tasks".into()));
            }
            // The second SparkSharder uses the reads dictionary rather
            // than the one used to plan the first join.
            let left = self.dictionary.getSequences();
            let right = header.getSequences();
            if left.len() != right.len() || left.iter().zip(right).any(|(a, b)| {
                a.getSequenceName() != b.getSequenceName()
                    || a.getSequenceLength() != b.getSequenceLength()
            }) {
                return Err(Failure(69, "Different split dictionaries across strict Spark joins".into()));
            }
        }
        let mut randomOwner = None;
        if let Some((first, last)) = self.overflow {
            // The task's coalesced input may include reads not ultimately
            // selected by its shards. The bound is conservative. Do not
            // assume that sharing even one position across tasks is safe.
            for task in &tasks {
                if task.reads.len() > self.cap && first < task.reads.end
                    && task.reads.start + self.cap <= last
                {
                    if randomOwner.replace(task.owner).is_some() {
                        return Err(Failure(69, "Shared random downsampling across Spark tasks".into()));
                    }
                }
            }
        }
        Ok(AssemblyLayout { tasks, strictPoints: strictHeader.map(|_| points), randomOwner })
    }
}

impl AssemblySplitPoints {
    pub(crate) fn assign<'a>(
        &self,
        dictionary: &SAMSequenceDictionary,
        spans: impl Iterator<Item = &'a SimpleInterval>,
    ) -> HtsResult<Vec<AssemblyTask>> {
        let records = self.records;
        let points = &self.points;
        let Some(first) = points.first() else {
            // The caller validates an empty first-split collection before
            // it initializes HC or creates an output file.
            return Ok(Vec::new());
        };
        let mut groups = RangePartitionCoalescer::new(self.partitions);
        let mut tasks: Vec<AssemblyTask> = Vec::new();
        let (mut left, mut right) = (0, 0);
        let mut owner = None;
        let mut contig = "";
        let mut index = -1;
        let mut prior = None;
        for (i, span) in spans.enumerate() {
            if contig != span.getContig() {
                contig = span.getContig();
                index = dictionary.getSequenceIndex(contig);
            }
            let start = (index, span.getStart());
            let end = (index, span.getEnd());
            if index < 0 || prior.is_some_and(|(a, b)| start < a || end < b || start == a && end == b) {
                return Err(Failure(69, "Split BAM requires distinct ordered assembly spans".into()));
            }
            prior = Some((start, end));
            // Extent i begins at point i and extends through point i+1
            // plus maxLocatableLength, including intervening contigs.
            while left + 1 < points.len() && points[left + 1].extended < start {
                left += 1;
            }
            while right < points.len() && points[right].start <= end {
                right += 1;
            }
            let (begin, through, from, to) = if right == 0 {
                // The insertion point for an unmatched earlier interval is
                // partition zero, even if the first surviving split is later.
                let end = if first.partition == 0 {
                    points.get(1).map_or(records, |p| p.record)
                } else { 0 };
                (0, 0, 0, end)
            } else {
                (points[left].partition, points[right - 1].partition, points[left].record,
                    points.get(right).map_or(records, |p| p.record))
            };
            let joined = groups.coalesce(self.partitions, begin, through)?;
            if owner == Some(*joined.start()) {
                let current = tasks.last_mut().ok_or("Missing current assembly partition")?;
                current.shards.end = i + 1;
                current.reads.end = current.reads.end.max(to);
            } else {
                owner = Some(*joined.start());
                tasks.push(AssemblyTask { owner: begin, reads: from..to, shards: i..i + 1 });
            }
        }
        Ok(tasks)
    }
}

pub(crate) struct Groups {
    keys: Vec<Option<AppendOnlyMap>>,
    contig: String,
    end: i32,
}

impl Groups {
    pub(crate) fn new() -> Self {
        Self::withPartitions(1)
    }

    pub(crate) fn withPartitions(count: usize) -> Self {
        Self {
            keys: (0..count).map(|_| None).collect(),
            contig: String::new(),
            end: 0,
        }
    }

    // Spark's HashPartitioner uses nonNegativeMod on the original
    // ShardBoundary hash. Each nonempty reduce partition then owns
    // an independent AppendOnlyMap with its own bucket traversal.
    fn insert(&mut self, key: ShardBoundary) {
        let i = if self.keys.len() == 1 {
            0
        } else {
            i64::from(key.hashCode()).rem_euclid(self.keys.len() as i64) as usize
        };
        self.keys[i]
            .get_or_insert_with(AppendOnlyMap::new)
            .insert(key, ShardBoundary::hashCode);
    }

    pub(crate) fn boundaries(self) -> impl Iterator<Item = ShardBoundary> {
        self.keys
            .into_iter()
            .flatten()
            .flat_map(|m| m.slots)
            .flatten()
    }
}

/// Local SparkSharder.shard(..., useShuffle = true) for one input and
/// one reduce partition. The values of each key stay in read order. Only
/// the keys follow Spark's AppendOnlyMap bucket order, across all contigs.
pub(crate) struct ShuffledReadShards<'a> {
    groups: Groups,
    candidates: HashMap<&'a SimpleInterval, &'a [SAMRecord]>,
}

impl<'a> ShuffledReadShards<'a> {
    pub(crate) fn new() -> Self {
        Self { groups: Groups::new(), candidates: HashMap::new() }
    }

    /// The walker passes the coordinate-sorted source and non-overlapping
    /// unpadded shards for one contig. Padding may make their spans overlap.
    pub(crate) fn addContig(
        &mut self, shards: &'a [ShardBoundary], reads: &'a [SAMRecord],
    ) -> HtsResult<()> {
        if reads.is_empty() || shards.is_empty() { return Ok(()); }
        let mut repeatedSpans = false;
        for pair in shards.windows(2) {
            let a = pair[0].getPaddedSpan();
            let b = pair[1].getPaddedSpan();
            if a.getStart() > b.getStart() || a.getEnd() > b.getEnd() {
                return Err(Failure(69, "Shuffling requires ordered padded spans".into()));
            }
            repeatedSpans |= a == b;
        }
        let mut active = 0;
        let mut introduced = 0;
        for (i, read) in reads.iter().enumerate() {
            let start = read.getAlignmentStart();
            let end = read.getAlignmentEnd().map_err(crate::queryname_sam::sam_error)?;
            if !mapped(read) || end < start {
                return Err(Failure(69, "Shuffling requires mapped reads with a reference span".into()));
            }
            while active < shards.len() && shards[active].getPaddedSpan().getEnd() < start {
                active += 1;
            }
            // An earlier read already introduced all active keys below
            // this cursor. Empty intervals are never emitted by groupByKey.
            let first = active.max(introduced);
            if first == shards.len() || shards[first].getPaddedSpan().getStart() > end {
                continue;
            }
            let next = first + shards[first..].partition_point(|s| s.getPaddedSpan().getStart() <= end);
            for shard in &shards[first..next] {
                // Keep only the source window. partitionReads tests the
                // end of any shorter alignment inside this window before
                // handing that record to the positional downsampler.
                let last = shard.getPaddedSpan().getEnd();
                let count = reads[i..].partition_point(|r| r.getAlignmentStart() <= last);
                self.candidates.insert(shard.getInterval(), &reads[i..i + count]);
            }
            if next == first + 1 {
                self.groups.insert(shards[first].clone().paddedShardBoundary());
            } else if repeatedSpans && shards[active..next].windows(2)
                .any(|p| p[0].getPaddedSpan() == p[1].getPaddedSpan())
            {
                // getOverlaps merges per-node sets into a second HashSet.
                // Avoid assuming an order for keys stored at a shared node.
                let [slot] = self.groups.keys.as_mut_slice() else {
                    return Err(Failure(69, "Repeated padded spans across shuffle partitions".into()));
                };
                let map = slot.get_or_insert_with(AppendOnlyMap::new);
                if !map.independentInsertions(&shards[first..next]) {
                    return Err(Failure(69, "Order-dependent Spark keys at a repeated padded span".into()));
                }
                for key in &shards[first..next] {
                    map.insert(key.clone().paddedShardBoundary(), ShardBoundary::hashCode);
                }
            } else {
                // OverlapDetector visits the interval tree in span order
                // and returns a JDK HashSet. Even old keys affect the
                // order in which collisions between new keys are resolved.
                let unsupported = || Failure(69, "Unsupported JDK overlap set".into());
                let mut keys = HashSet::new();
                for shard in &shards[active..next] {
                    keys.add(shard.clone().paddedShardBoundary()).map_err(|_| unsupported())?;
                }
                for key in keys.iter().map_err(|_| unsupported())? {
                    self.groups.insert(key.clone());
                }
            }
            introduced = next;
        }
        Ok(())
    }

    pub(crate) fn shards(self) -> impl Iterator<Item = HtsResult<(ShardBoundary, &'a [SAMRecord])>> + 'a {
        let candidates = self.candidates;
        self.groups.boundaries().map(move |shard| {
            let reads = candidates.get(shard.getInterval()).copied()
                .ok_or_else(|| Failure(3, "Missing shuffled read shard".into()))?;
            Ok((shard, reads))
        })
    }
}

#[derive(Default)]
pub(crate) struct Ranges {
    chunks: HashMap<SimpleInterval, (u64, u64)>,
    current: Option<SimpleInterval>,
    offset: u64,
}

impl SparkSharder {
    // joinOverlapping computes split points before the first downstream
    // task. With no split point an unmatched shard is assigned to the last
    // extent, whose index is -1. An empty list of shards never does this.
    pub(crate) fn validateFirstSplitPoint(
        reads: &[SAMRecord],
        dictionary: &SAMSequenceDictionary,
        hasShards: bool,
        partitions: usize,
    ) -> HtsResult<()> {
        let Some(first) = reads.first() else {
            if hasShards {
                return Err(Failure(3, format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {partitions}"
                )));
            }
            return Ok(());
        };
        Self::splitContig(first, dictionary).map(|_| ())
    }

    fn splitContig(read: &SAMRecord, dictionary: &SAMSequenceDictionary) -> HtsResult<i32> {
        let name = mapped(read).then(|| read.getReferenceName());
        let index = name.map_or(-1, |c| dictionary.getSequenceIndex(c));
        if index < 0 {
            let label = name.unwrap_or("null");
            return Err(Failure(3, format!(
                "java.lang.IllegalStateException: Contig not found in sequence dictionary: {label}"
            )));
        }
        Ok(index)
    }

    pub(crate) fn new(
        intervals: Option<&[SimpleInterval]>,
        dict: &SAMSequenceDictionary,
        size: i32,
    ) -> Self {
        let mut ranges = HashMap::<String, Vec<(i32, i32)>>::new();
        if let Some(intervals) = intervals {
            for region in intervals {
                ranges
                    .entry(region.getContig().to_owned())
                    .or_default()
                    .push((region.getStart(), region.getEnd()));
            }
        } else {
            for sequence in dict.getSequences() {
                if let Some(contig) = sequence.getSequenceName() {
                    ranges.insert(contig.to_owned(), vec![(1, sequence.getSequenceLength())]);
                }
            }
        }
        Self {
            intervals: ranges,
            size,
        }
    }

    fn boundary(&self, contig: &str, start: i32, end: i32, pos: i32) -> HtsResult<SimpleInterval> {
        let from = start + ((pos - start) / self.size) * self.size;
        crate::shard::nextShardInterval(contig, from, end, self.size)
    }

    pub(crate) fn interval(&self, contig: &str, pos: i32) -> HtsResult<SimpleInterval> {
        let regions = self.intervals.get(contig).ok_or("Missing shard contig")?;
        let &(start, end) = regions
            .get(regions.partition_point(|&(_, last)| last < pos))
            .ok_or("Missing shard interval")?;
        self.boundary(contig, start, end, pos)
    }

    // A read can overlap a shard even when it contributes no pileup
    // elements there. Such keys must still participate in groupByKey.
    pub(crate) fn groupByKey(&self, groups: &mut Groups, read: &SAMRecord) -> HtsResult<()> {
        if !mapped(read) {
            return Ok(());
        }
        let contig = read.getReferenceName();
        let end = read
            .getAlignmentEnd()
            .map_err(|e| Failure(3, e.to_string()))?;
        self.groupByLocatable(groups, contig, read.getAlignmentStart(), end)
    }

    pub(crate) fn groupByLocatable(
        &self,
        groups: &mut Groups,
        contig: &str,
        start: i32,
        end: i32,
    ) -> HtsResult<()> {
        let Some(ranges) = self.intervals.get(contig) else {
            return Ok(());
        };
        if groups.contig != contig {
            groups.contig = contig.to_owned();
            groups.end = 0;
        }
        if end < start || end <= groups.end {
            return Ok(());
        }
        let previous = groups.end;
        let mut overlaps = Vec::new();
        let mut newKeys = 0;
        for &(from, to) in &ranges[ranges.partition_point(|&(_, last)| last < start)..] {
            if from > end {
                break;
            }
            let mut pos = from.max(start);
            while pos <= end.min(to) {
                let span = self.boundary(contig, from, to, pos)?;
                let key = ShardBoundary::new(span.clone(), span)?.paddedShardBoundary();
                let last = key.getEnd();
                groups.end = groups.end.max(last);
                if last > previous {
                    newKeys += 1;
                }
                overlaps.push(key);
                if last == i32::MAX {
                    break;
                }
                pos = last + 1;
            }
        }
        // OverlapDetector.getOverlaps() collects all overlaps of this
        // read in a JDK HashSet before emitting them into groupByKey.
        // In a sparse interval list a single read can introduce multiple
        // unrelated keys. Their relative order determines probe collisions.
        if newKeys == 1 {
            if let Some(key) = overlaps.pop() {
                groups.insert(key);
            }
        } else if newKeys > 1 {
            let unsupported = || Failure(69, "Unsupported JDK overlap set".into());
            let mut keys = HashSet::new();
            for key in overlaps {
                keys.add(key).map_err(|_| unsupported())?;
            }
            for key in keys.iter().map_err(|_| unsupported())? {
                if key.getEnd() > previous {
                    groups.insert(key.clone());
                }
            }
        }
        Ok(())
    }

    pub(crate) fn record(
        &self,
        ranges: &mut Ranges,
        contig: &str,
        pos: i32,
        len: usize,
    ) -> HtsResult<()> {
        if ranges
            .current
            .as_ref()
            .is_none_or(|s| s.getContig() != contig || s.getEnd() < pos)
        {
            let key = self.interval(contig, pos)?;
            ranges.chunks.insert(key.clone(), (ranges.offset, 0));
            ranges.current = Some(key);
        }
        let current = ranges.current.as_ref().ok_or("Missing shard")?;
        let chunk = ranges.chunks.get_mut(current).ok_or("Missing shard span")?;
        chunk.1 += len as u64;
        ranges.offset += len as u64;
        Ok(())
    }

    pub(crate) fn shard<W: Write>(
        groups: Groups,
        mut ranges: Ranges,
        mut source: impl Read + Seek,
        outputs: usize,
        mut open: impl FnMut(usize) -> io::Result<W>,
    ) -> io::Result<()> {
        // A shuffle RDD has no cached preferred host here. Spark coalesces
        // contiguous partitions using floor(i * parents / outputs), retaining
        // empty output files and the map iteration order within each parent.
        let parents = groups.keys.len();
        let mut maps = groups.keys.into_iter();
        let mut begin = 0;
        for n in 0..outputs {
            let end = (n + 1) * parents / outputs;
            let mut output = open(n)?;
            for key in maps
                .by_ref()
                .take(end - begin)
                .flatten()
                .flat_map(|m| m.slots)
                .flatten()
            {
                if let Some((start, len)) = ranges.chunks.remove(key.getInterval()) {
                    source.seek(SeekFrom::Start(start))?;
                    if io::copy(&mut source.by_ref().take(len), &mut output)? != len {
                        return Err(io::Error::other("Incomplete input for shuffled pileup"));
                    }
                }
            }
            output.flush()?;
            begin = end;
        }
        if !ranges.chunks.is_empty() {
            return Err(io::Error::other("Unassigned pileup shards"));
        }
        Ok(())
    }
}
