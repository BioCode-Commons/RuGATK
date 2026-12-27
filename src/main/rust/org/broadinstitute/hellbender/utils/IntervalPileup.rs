//! IntervalPileup.of for local indexed alignments and for existing read
//! lists. Each row retains the original read, even for overlapping mates.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reads_context::{ReadsContext, ReadsDataSource},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    utils_reference_bases_native::ReferenceBases,
};
use ruhtsjdk::htsjdk::samtools::{reference::ReferenceSequence, SAMRecord};
use std::{borrow::Cow, fmt};
#[path = "ByteMapIntervalPileup.rs"]
mod byte_map;
#[path = "EmptyIntervalPileup.rs"]
mod empty;
pub use byte_map::{ByteMapIntervalPileup, Element, Insert};
pub use empty::EmptyIntervalPileup;
pub const NO_BQ: u8 = 255;
pub const GAP: u8 = b'-';
pub const NO_BASE: u8 = 255;

fn illegal(message: impl fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
fn bounds(index: i32, n: usize) -> Failure {
    Failure(
        3,
        format!("java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {n}"),
    )
}
// Byte arrays and Lists throw different exception classes on a bad index.
fn arrayBounds(index: i32, n: usize) -> Failure {
    Failure(
        3,
        format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {n}"
        ),
    )
}
fn validIndex(i: i32, n: usize) -> HtsResult<()> {
    if i < 0 {
        return Err(illegal(format!("the index cannot be negative: {i}")));
    }
    if i as usize >= n {
        return Err(illegal(format!(
            "the index points past the last element of the collection or array: {i} > {}",
            n as i64 - 1
        )));
    }
    Ok(())
}

/// One handle per alignment, reused across interval queries. ReadsContext
/// is queried with no additional filtering, as in ReadsDataSource.query.
pub struct Alignment(ReadsDataSource);
impl Alignment {
    pub fn open(path: &str, index: Option<&str>) -> HtsResult<Self> {
        ReadsDataSource::open(path, index).map(Self)
    }
    pub fn close(self) -> HtsResult<()> {
        self.0.close()
    }
}

pub enum IntervalPileup<'a> {
    Empty(EmptyIntervalPileup<'a>),
    ByteMap(ByteMapIntervalPileup<'a>),
}

impl IntervalPileup<'static> {
    pub fn of(
        loc: &SimpleInterval,
        aln: &mut Alignment,
        reference: &mut ReferenceContext,
    ) -> HtsResult<Self> {
        let (contig, start, end) = (loc.getContig(), loc.getStart(), loc.getEnd());
        if start > end {
            return Err(illegal("start must be less than end"));
        }
        let seq = reference
            .getSequenceDictionary()?
            .getSequence(contig)
            .ok_or_else(|| illegal(format!("unknown contig id {contig}")))?;
        if start <= 0 {
            return Err(illegal("the start must be greater than 0"));
        }
        if end > seq.getSequenceLength() {
            return Err(illegal(
                "the end must be less than the sequence length or equal to",
            ));
        }
        let index = seq.getSequenceIndex();
        let bases = reference.getBases(contig, start, end)?.into_owned();
        let span = ReferenceBases::withInterval(
            ReferenceSequence::new(contig, index, bases),
            Cow::Owned(loc.clone()),
        )?;
        let mut data = ReadsContext::new(Some(&mut aln.0), Some(loc), None);
        let reads = data.iterator()?.collect::<HtsResult<Vec<_>>>()?;
        Self::ofReads(reads, span)
    }
}
impl<'a> IntervalPileup<'a> {
    pub fn ofReads(reads: Vec<SAMRecord>, reference: ReferenceBases<'a>) -> HtsResult<Self> {
        // Test emptiness before mapping and coordinate filtering.
        if reads.is_empty() {
            Ok(Self::Empty(EmptyIntervalPileup::new(reference)))
        } else {
            ByteMapIntervalPileup::new(reference, reads).map(Self::ByteMap)
        }
    }
    pub fn reads(&self) -> &[SAMRecord] {
        match self {
            Self::Empty(x) => x.reads(),
            Self::ByteMap(x) => x.reads(),
        }
    }
    pub fn reference(&self) -> &ReferenceBases<'a> {
        match self {
            Self::Empty(x) => x.reference(),
            Self::ByteMap(x) => x.reference(),
        }
    }
    pub fn width(&self) -> i32 {
        self.reference().getInterval().size()
    }
    pub fn height(&self) -> i32 {
        self.reads().len() as i32
    }
    fn data(&self) -> HtsResult<&ByteMapIntervalPileup<'a>> {
        match self {
            Self::ByteMap(x) => Ok(x),
            Self::Empty(x) => Err(x.outOfBounds()),
        }
    }
    pub fn element(&self, read: &SAMRecord) -> HtsResult<Option<Element<'_>>> {
        match self {
            Self::Empty(_) => Ok(None),
            Self::ByteMap(x) => x.element(read),
        }
    }
    pub fn elementAt(&self, row: i32) -> HtsResult<Element<'_>> {
        if matches!(self, Self::Empty(_)) {
            // Collections.EMPTY_LIST.get has its own diagnostic.
            return Err(Failure(
                3,
                format!("java.lang.IndexOutOfBoundsException: Index: {row}"),
            ));
        }
        let read = self
            .reads()
            .get(row as usize)
            .ok_or_else(|| bounds(row, self.reads().len()))?;
        self.element(read)?
            .ok_or_else(|| bounds(row, self.reads().len()))
    }
    pub fn baseAt(&self, row: i32, col: i32) -> HtsResult<u8> {
        let m = self.data()?;
        let row = m
            .elementByIndex(row)
            .map_err(|_| arrayBounds(row, m.reads().len()))?;
        row.baseAt(col)
    }
    pub fn qualAt(&self, row: i32, col: i32) -> HtsResult<u8> {
        let m = self.data()?;
        let row = m
            .elementByIndex(row)
            .map_err(|_| arrayBounds(row, m.reads().len()))?;
        row.qualAt(col)
    }
    pub fn readAt(&self, row: i32, col: i32) -> HtsResult<Option<&SAMRecord>> {
        let element = self.data()?.elementByIndex(row)?;
        Ok((col >= element.minColumn() && col <= element.maxColumn()).then(|| element.read()))
    }
    pub fn readsAt(&self, row: i32, col: i32) -> HtsResult<&[SAMRecord]> {
        Ok(self.readAt(row, col)?.map_or(&[], std::slice::from_ref))
    }
    pub fn insertAt(&self, row: i32, col: i32) -> HtsResult<Option<Insert<'_>>> {
        let map = self.data()?;
        Ok(map.elementByIndex(row).ok().and_then(|el| el.insertAt(col)))
    }
    pub fn hasInsertAt(&self, row: i32, col: i32) -> HtsResult<bool> {
        Ok(self.data()?.elementByIndex(row)?.hasInsertAt(col))
    }
    pub fn insertBasesAt(&self, row: i32, col: i32) -> HtsResult<Option<Vec<u8>>> {
        self.data()?.elementByIndex(row)?.insertBasesAt(col)
    }
    pub fn insertQualsAt(&self, row: i32, col: i32) -> HtsResult<Option<Vec<u8>>> {
        self.data()?.elementByIndex(row)?.insertQualsAt(col)
    }
}
