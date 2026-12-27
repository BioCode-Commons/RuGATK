//! A biological fragment retains one or two original read references.
//! Selection order and the interval on the first read's assigned contig match
//! Fragment.createAndAvoidFailure in GATK 4.7.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct Fragment<'a> {
    interval: SimpleInterval,
    reads: [&'a SAMRecord; 2],
    count: usize,
}

fn bounds(read: &SAMRecord) -> HtsResult<(i32, i32)> {
    if read.getReadUnmappedFlag() || read.getReferenceName() == "*" || read.getAlignmentStart() == 0
    {
        return Ok((0, 0));
    }
    Ok((
        read.getAlignmentStart(),
        read.getAlignmentEnd().map_err(sam_error)?,
    ))
}
impl<'a> Fragment<'a> {
    pub fn create(reads: &[&'a SAMRecord]) -> HtsResult<Self> {
        let Some(&first) = reads.first() else {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Need one or two reads to construct a fragment",
            ));
        };
        if reads.len() > 2 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "Cannot construct fragment from more than two reads",
            ));
        }
        let (mut start, mut end) = bounds(first)?;
        let mut selected = [first; 2];
        if let Some(&second) = reads.get(1) {
            let (left, right) = bounds(second)?;
            start = start.min(left);
            end = end.max(right);
            selected[1] = second;
        }
        let interval = SimpleInterval::new(
            Some(first.getReferenceName()),
            start.min(end),
            start.max(end),
        )
        .map_err(|e| exception(e.class, e.message))?;
        Ok(Self {
            interval,
            reads: selected,
            count: reads.len(),
        })
    }
    pub fn createAndAvoidFailure(
        reads: &[&'a SAMRecord],
        mut warn: impl FnMut(&str),
    ) -> HtsResult<Self> {
        if reads.len() <= 2 {
            return Self::create(reads);
        }
        let mut primary = reads.iter().copied().filter(|r| {
            !r.getDuplicateReadFlag()
                && !r.isSecondaryAlignment()
                && !r.getSupplementaryAlignmentFlag()
        });
        let Some(first) = primary.next() else {
            return Self::create(&reads[..1]);
        };
        let Some(second) = primary.next() else {
            return Self::create(&[first]);
        };
        // The original warning says random, but the selection is subList(0, 2).
        if primary.next().is_some() {
            warn("More than two reads with the same name found.  Using two reads randomly to combine as a fragment.");
        }
        Self::create(&[first, second])
    }
    pub(crate) fn interval(&self) -> &SimpleInterval {
        &self.interval
    }
    pub fn getReads(&self) -> &[&'a SAMRecord] {
        &self.reads[..self.count]
    }
    pub fn getContig(&self) -> &str {
        self.interval.getContig()
    }
    pub fn getStart(&self) -> i32 {
        self.interval.getStart()
    }
    pub fn getEnd(&self) -> i32 {
        self.interval.getEnd()
    }
}
