//! MultiVariantDataSource.getMergedIteratorFromDataSources.
//! Source order alone does not break ties. A Java PriorityQueue retains its
//! heap between consecutive starts, so changing a prior start can change the
//! first observed alternate allele at a later locus.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, simple_interval::SimpleInterval, variant_walker::native::user};
use ruhtsjdk::htsjdk::{
    samtools::{
        util::{CloseableIterator, MergingIterator},
        SAMSequenceDictionary,
    },
    variant::{
        variantcontext::VariantContext as VC,
        vcf::{VCFFileReader, VCFReader},
    },
};
use std::{io, rc::Rc};

type Records<'a> = Box<dyn Iterator<Item = io::Result<VC>> + 'a>;
type Record = Rc<io::Result<VC>>;
struct Source<'a>(std::iter::Peekable<Records<'a>>);
impl Iterator for Source<'_> {
    type Item = Record;
    fn next(&mut self) -> Option<Record> {
        self.0.next().map(Rc::new)
    }
}
impl CloseableIterator for Source<'_> {
    fn hasNext(&mut self) -> bool {
        self.0.peek().is_some()
    }
    fn close(&mut self) {
        self.0 = (Box::new(std::iter::empty()) as Records<'_>).peekable();
    }
}

// Each query cursor borrows the reader. For a disjoint interval list,
// release a bounded window before advancing the reader to the next query.
// Keep a single heap across windows. Filter overlapping leading records
// already seen at a previous window/interval, as FeatureDataSource does.
fn windowed<'a>(reader: &'a mut VCFFileReader, ranges: &'a [SimpleInterval]) -> Records<'a> {
    let mut next = 0;
    let mut lower = None;
    let mut records = Vec::new().into_iter();
    Box::new(std::iter::from_fn(move || loop {
        if let Some(vc) = records.next() {
            return Some(vc);
        }
        let range = ranges.get(next)?;
        let start = lower.unwrap_or_else(|| range.getStart());
        let end = start.saturating_add(2047).min(range.getEnd());
        let prev = next.checked_sub(1).and_then(|i| ranges.get(i));
        let mut cursor = match reader.query(range.getContig(), start, end) {
            Ok(cursor) => cursor,
            Err(e) => {
                next = ranges.len();
                return Some(Err(e));
            }
        };
        records = cursor
            .by_ref()
            .filter(|r| {
                r.as_ref().map_or(true, |vc| {
                    if lower.is_some() {
                        return vc.getStart() >= start;
                    }
                    !prev.is_some_and(|p| {
                        p.getContig() == vc.getContig()
                            && vc.getStart() <= p.getEnd()
                            && vc.getEnd() >= p.getStart()
                    })
                })
            })
            .collect::<Vec<_>>()
            .into_iter();
        cursor.close();
        if end == range.getEnd() {
            next += 1;
            lower = None;
        } else {
            lower = Some(end + 1);
        }
    }))
}

pub(crate) fn getMergedIteratorFromDataSources(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    mut apply: impl FnMut(&mut Vec<VC>) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut sources = Vec::with_capacity(readers.len());
    for reader in readers {
        let records: Records<'_> = match intervals {
            None => reader.iterator().map_err(user)?,
            Some([range]) => reader
                .query(range.getContig(), range.getStart(), range.getEnd())
                .map_err(user)?,
            Some(ranges) => windowed(reader, ranges),
        };
        sources.push(Source(records.peekable()));
    }
    let key = |vc: &VC| (dictionary.getSequenceIndex(vc.getContig()), vc.getStart());
    let compare = |a: &Record, b: &Record| match (a.as_ref(), b.as_ref()) {
        (Ok(x), Ok(y)) => key(x).cmp(&key(y)) as i32,
        _ => 0,
    };
    let merged = MergingIterator::withComparatorName(
        compare,
        sources,
        "htsjdk.variant.variantcontext.VariantContextComparator",
    )
    .map_err(user)?;
    let mut group = Vec::<Record>::new();
    let mut previous = None;
    let mut records = Vec::new();
    // MergingIterator only retains the most recently returned record.
    // At each new position the preceding group is uniquely owned.
    let mut emit = |group: &mut Vec<Record>| -> HtsResult<()> {
        for value in group.drain(..) {
            records.push(match Rc::try_unwrap(value) {
                Ok(result) => result.map_err(user)?,
                Err(value) => value.as_ref().as_ref().map_err(user)?.clone(),
            });
        }
        apply(&mut records)?;
        records.clear();
        Ok(())
    };
    for record in merged {
        let record = record.map_err(user)?;
        let vc = record.as_ref().as_ref().map_err(user)?;
        let at = key(vc);
        if at.0 < 0 {
            return Err(user(format!(
                "Contig {} is not present in the reference dictionary",
                vc.getContig()
            )));
        }
        if startsOnly
            && intervals.is_some_and(|r| {
                !r.iter().any(|i| {
                    i.getContig() == vc.getContig()
                        && i.getStart() <= vc.getStart()
                        && i.getEnd() >= vc.getStart()
                })
            })
        {
            continue;
        }
        if previous.is_some_and(|p| p != at) {
            emit(&mut group)?;
        }
        previous = Some(at);
        group.push(record);
    }
    if !group.is_empty() {
        emit(&mut group)?;
    }
    Ok(())
}
