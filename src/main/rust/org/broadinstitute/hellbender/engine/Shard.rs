//! One-based inclusive shards. Keep the division lazy so callers can skip
//! empty regions without materializing all chromosome-sized partitions.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub trait Shard: IntoIterator {
    fn getInterval(&self) -> &SimpleInterval;
    fn getPaddedInterval(&self) -> &SimpleInterval;
    fn getStart(&self) -> i32 {
        self.getInterval().getStart()
    }
    fn getEnd(&self) -> i32 {
        self.getInterval().getEnd()
    }
    fn getContig(&self) -> &str {
        self.getInterval().getContig()
    }
}

fn invalid(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

pub(crate) fn validateShardSize(shardSize: i32) -> HtsResult<()> {
    if shardSize < 1 {
        return Err(invalid("shardSize must be >= 1"));
    }
    Ok(())
}

// PileupSpark and VariantWalkerSpark materialize only the shards with
// records. Check the skipped final addition as well: Java overflows int
// before opening an output, even when the requested interval has no data.
pub(crate) fn validateSparseIntervals(
    intervals: Option<&[SimpleInterval]>,
    dictionary: &SAMSequenceDictionary,
    size: i32,
) -> HtsResult<()> {
    validateShardSize(size)?;
    let check = |contig: &str, start: i32, end: i32| -> HtsResult<()> {
        if end > i32::MAX - size {
            let last = start + (end - start) / size * size;
            if last > i32::MAX - size {
                let after = last.wrapping_add(size);
                // At exactly MIN_VALUE the wrapped end (after - 1) is
                // still MAX_VALUE. The following start is invalid instead.
                let invalid = if after == i32::MIN { after } else { last };
                nextShardInterval(contig, invalid, end, size)?;
            }
        }
        Ok(())
    };
    if let Some(regions) = intervals {
        for region in regions {
            check(region.getContig(), region.getStart(), region.getEnd())?;
        }
    } else {
        for seq in dictionary.getSequences() {
            if let Some(name) = seq.getSequenceName() {
                check(name, 1, seq.getSequenceLength())?;
            }
        }
    }
    Ok(())
}

pub fn divideIntervalIntoShards<'a>(
    interval: &'a SimpleInterval,
    shardSize: i32,
    shardPadding: i32,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<ShardDivision<'a>> {
    divideIntervalIntoShardsWithStep(interval, shardSize, shardSize, shardPadding, dictionary)
}

pub fn divideIntervalIntoShardsWithStep<'a>(
    interval: &'a SimpleInterval,
    shardSize: i32,
    shardStep: i32,
    shardPadding: i32,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<ShardDivision<'a>> {
    validateShardSize(shardSize)?;
    if shardStep < 1 {
        return Err(invalid("shardStep must be >= 1"));
    }
    if shardPadding < 0 {
        return Err(invalid("shardPadding must be >= 0"));
    }
    let contigLength = dictionary.getSequence(interval.getContig())
        .map(|seq| seq.getSequenceLength())
        .filter(|&length| interval.getEnd() <= length)
        .ok_or_else(|| invalid(&format!(
            "Interval {interval} not within the bounds of a contig in the provided dictionary"
        )))?;
    Ok(ShardDivision {
        interval, shardSize, shardStep, shardPadding, contigLength, start: interval.getStart(),
    })
}

pub struct ShardDivision<'a> {
    interval: &'a SimpleInterval,
    shardSize: i32,
    shardStep: i32,
    shardPadding: i32,
    contigLength: i32,
    start: i32,
}

pub(crate) fn nextShardInterval(
    contig: &str, start: i32, end: i32, shardSize: i32,
) -> HtsResult<SimpleInterval> {
    let last = start.wrapping_add(shardSize).wrapping_sub(1).min(end);
    SimpleInterval::new(Some(contig), start, last).map_err(|e| Failure(3, e.to_string()))
}

impl ShardDivision<'_> {
    // LocusWalkerSpark traverses unpadded intervals. Do not allocate the
    // duplicate padded interval and ShardBoundary in that traversal.
    pub(crate) fn nextInterval(&mut self) -> HtsResult<Option<SimpleInterval>> {
        if self.start > self.interval.getEnd() {
            return Ok(None);
        }
        let result = nextShardInterval(
            self.interval.getContig(), self.start, self.interval.getEnd(), self.shardSize,
        )?;
        self.start = self.start.wrapping_add(self.shardStep);
        Ok(Some(result))
    }

    pub fn nextBoundary(&mut self) -> HtsResult<Option<ShardBoundary>> {
        let Some(span) = self.nextInterval()? else { return Ok(None) };
        let padded = span.expandWithinContig(self.shardPadding, self.contigLength)
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| invalid("Null object is not allowed here."))?;
        ShardBoundary::new(span, padded).map(Some)
    }
}
