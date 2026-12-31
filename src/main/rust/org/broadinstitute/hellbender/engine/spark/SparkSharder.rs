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

struct AppendOnlyMap {
    slots: Vec<Option<ShardBoundary>>,
    size: usize,
}

impl AppendOnlyMap {
    fn new() -> Self {
        Self {
            slots: vec![None; 64],
            size: 0,
        }
    }

    fn insert(&mut self, key: ShardBoundary) {
        let mask = self.slots.len() - 1;
        let mut position = rehash(key.hashCode()) as usize & mask;
        let mut step = 1;
        while let Some(previous) = &self.slots[position] {
            if *previous == key {
                return;
            }
            position = (position + step) & mask;
            step += 1;
        }
        self.slots[position] = Some(key);
        self.size += 1;
        if self.size * 10 > self.slots.len() * 7 {
            let capacity = self.slots.len() * 2;
            let old = std::mem::replace(&mut self.slots, vec![None; capacity]);
            self.size = 0;
            for key in old.into_iter().flatten() {
                self.insert(key);
            }
        }
    }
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
            next < contig || next == contig
                && start.saturating_add(self.maxLocatableLength) < interval.getStart()
        }) {
            self.splitPoints.pop_front();
        }
        let end = (contig, interval.getEnd());
        let first = self.splitPoints.front().ok_or("Missing split point for shard")?.0;
        // The read which caused the previous loci to be emitted can belong
        // to the next shard. Do not include that partition prematurely.
        let last = self.splitPoints.iter().rev()
            .find(|&&(_, next, start)| (next, start) <= end)
            .ok_or("Missing partition overlap for shard")?.0;
        self.shardEnd = Some(end);
        let group = self.coalescer.coalesce(self.count, first, last)?;
        Ok(*group.start())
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
    pub(crate) fn insert(&mut self, key: ShardBoundary) {
        let i = if self.keys.len() == 1 {
            0
        } else {
            i64::from(key.hashCode()).rem_euclid(self.keys.len() as i64) as usize
        };
        self.keys[i]
            .get_or_insert_with(AppendOnlyMap::new)
            .insert(key);
    }

    pub(crate) fn boundaries(self) -> impl Iterator<Item = ShardBoundary> {
        self.keys
            .into_iter()
            .flatten()
            .flat_map(|m| m.slots)
            .flatten()
    }
}

#[derive(Default)]
pub(crate) struct Ranges {
    chunks: HashMap<SimpleInterval, (u64, u64)>,
    current: Option<SimpleInterval>,
    offset: u64,
}

impl SparkSharder {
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
