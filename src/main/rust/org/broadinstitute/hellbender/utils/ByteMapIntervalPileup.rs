//! Dense row-major bases and qualities. A row refers to its read's
//! insertion spans without making a second copy of the sequence.
use super::*;
use ruhtsjdk::htsjdk::samtools::CigarOperator as Op;
use std::collections::HashMap;

fn invalid(e: impl fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

pub struct ByteMapIntervalPileup<'a> {
    referenceBases: ReferenceBases<'a>,
    reads: Vec<SAMRecord>,
    elements: Vec<Row>,
    elementByRead: HashMap<i32, usize>,
    width: usize,
    bases: Vec<u8>,
    quals: Vec<u8>,
}
#[derive(Clone, Copy)]
struct Span {
    offset: usize,
    column: i32,
    length: usize,
}
struct Row {
    previous: Option<usize>,
    minColumn: i32,
    maxColumn: i32,
    inserts: Vec<Span>,
}
#[derive(Clone, Copy)]
pub struct Element<'a> {
    row: usize,
    read: &'a SAMRecord,
    data: &'a Row,
    bases: &'a [u8],
    quals: &'a [u8],
}
#[derive(Clone, Copy)]
pub struct Insert<'a> {
    read: &'a SAMRecord,
    span: Span,
}

impl<'a> ByteMapIntervalPileup<'a> {
    pub(super) fn new(
        referenceBases: ReferenceBases<'a>,
        reads: Vec<SAMRecord>,
    ) -> HtsResult<Self> {
        let interval = referenceBases.getInterval();
        let width = interval.size() as usize;
        let mut ordered = Vec::new();
        for read in reads {
            let start = read.getAlignmentStart();
            if read.getReadUnmappedFlag()
                || read.getReferenceName() == "*"
                || start == 0
                || start > interval.getEnd()
            {
                continue;
            }
            let end = read.getAlignmentEnd().map_err(invalid)?;
            if end >= interval.getStart() {
                ordered.push((start, end, read));
            }
        }
        ordered.sort_by(|(a, b, x), (c, d, y)| {
            a.cmp(c).then(b.cmp(d)).then_with(|| {
                x.getReadName()
                    .unwrap_or("")
                    .encode_utf16()
                    .cmp(y.getReadName().unwrap_or("").encode_utf16())
            })
        });
        let reads: Vec<_> = ordered.into_iter().map(|(_, _, r)| r).collect();
        let size = width
            .checked_mul(reads.len())
            .ok_or_else(|| Failure(3, "java.lang.OutOfMemoryError: Java heap space".into()))?;
        let mut bases = vec![0; size];
        let mut quals = vec![0; size];
        let mut elements = Vec::with_capacity(reads.len());
        let mut elementByRead = HashMap::with_capacity(reads.len());
        for (i, read) in reads.iter().enumerate() {
            let range = i * width..(i + 1) * width;
            let mut row = Row::new(
                read,
                interval.getStart(),
                &mut bases[range.clone()],
                &mut quals[range],
            )?;
            row.previous = elementByRead.insert(read.hashCode().map_err(invalid)?, i);
            elements.push(row);
        }
        Ok(Self {
            referenceBases,
            reads,
            elements,
            elementByRead,
            width,
            bases,
            quals,
        })
    }
    pub fn reads(&self) -> &[SAMRecord] {
        &self.reads
    }
    pub fn reference(&self) -> &ReferenceBases<'a> {
        &self.referenceBases
    }
    pub(super) fn elementByIndex(&self, n: i32) -> HtsResult<Element<'_>> {
        let row = n as usize;
        let data = self
            .elements
            .get(row)
            .ok_or_else(|| bounds(n, self.reads.len()))?;
        let range = row * self.width..(row + 1) * self.width;
        Ok(Element {
            row,
            data,
            read: &self.reads[row],
            bases: &self.bases[range.clone()],
            quals: &self.quals[range],
        })
    }
    pub fn element(&self, read: &SAMRecord) -> HtsResult<Option<Element<'_>>> {
        let mut current = self
            .elementByRead
            .get(&read.hashCode().map_err(invalid)?)
            .copied();
        while let Some(i) = current {
            if std::ptr::eq(read, &self.reads[i]) || read.equals(&self.reads[i]).map_err(invalid)? {
                return self.elementByIndex(i as i32).map(Some);
            }
            current = self.elements[i].previous;
        }
        Ok(None)
    }
}

fn copyRead(data: &[u8], offset: usize, dest: &mut [u8], dst: usize, n: usize) -> HtsResult<usize> {
    if n == 0 || data.is_empty() {
        return Ok(0);
    }
    validIndex(offset as i32, data.len())?;
    let count = n.min(data.len() - offset);
    if dst > dest.len() || count > dest.len() - dst {
        return Err(bounds(dst.saturating_add(count) as i32, dest.len()));
    }
    dest[dst..dst + count].copy_from_slice(&data[offset..offset + count]);
    Ok(count)
}
fn fillAligned(
    data: &[u8],
    offset: usize,
    dest: &mut [u8],
    dst: usize,
    n: usize,
    pad: u8,
) -> HtsResult<()> {
    let copied = copyRead(data, offset, dest, dst, n)?;
    if copied < n {
        // The upstream aligned copy subtracts the number copied from
        // both ends of the unfilled range. Preserve this unusual bound.
        let (left, right) = (dst + copied, dst + n - copied);
        if left > right {
            return Err(illegal(format!("fromIndex({left}) > toIndex({right})")));
        }
        dest[left..right].fill(pad);
    }
    Ok(())
}

impl Row {
    fn new(read: &SAMRecord, start: i32, bases: &mut [u8], quals: &mut [u8]) -> HtsResult<Self> {
        let cigar = read.getCigar().map_err(invalid)?;
        let mut referenceOffset = read.getAlignmentStart() - start;
        let mut readOffset = 0usize;
        let minColumn = referenceOffset.max(0);
        let maxColumn = (bases.len() as i32 - 1).min(
            referenceOffset
                .wrapping_add(cigar.getReferenceLength())
                .wrapping_sub(1),
        );
        let limit = maxColumn + 1;
        if limit < 0 || minColumn as usize > bases.len() {
            return Err(bounds(limit, bases.len()));
        }
        for (row, pad) in [(&mut *bases, NO_BASE), (&mut *quals, NO_BQ)] {
            row[..minColumn as usize].fill(pad);
            row[limit as usize..].fill(pad);
        }
        let mut inserts = Vec::new();
        for ce in cigar.getCigarElements() {
            if referenceOffset > limit {
                break;
            }
            let op = ce.getOperator();
            let length = ce.getLength();
            let next = referenceOffset.wrapping_add(if op.consumesReferenceBases() {
                length
            } else {
                0
            });
            if next >= minColumn {
                let from = referenceOffset.max(minColumn);
                let n = (next.min(limit) - from).max(0) as usize;
                if op.isAlignment() {
                    let src = readOffset + (from - referenceOffset) as usize;
                    fillAligned(
                        read.getReadBases().unwrap_or_default(),
                        src,
                        bases,
                        from as usize,
                        n,
                        b'N',
                    )?;
                    fillAligned(
                        read.getBaseQualities().unwrap_or_default(),
                        src,
                        quals,
                        from as usize,
                        n,
                        NO_BQ,
                    )?;
                } else if op == Op::I {
                    inserts.push(Span {
                        offset: readOffset,
                        column: referenceOffset - 1,
                        length: length as usize,
                    });
                } else if matches!(op, Op::D | Op::N) {
                    let range = from as usize..from as usize + n;
                    bases[range.clone()].fill(GAP);
                    quals[range].fill(NO_BQ);
                }
            }
            if op.consumesReadBases() {
                readOffset += length as usize
            }
            referenceOffset = next;
        }
        Self::mergeAdjacentInserts(&mut inserts);
        Self::consolidateInserts(&mut inserts);
        Ok(Self {
            previous: None,
            minColumn,
            maxColumn,
            inserts,
        })
    }
    fn mergeAdjacentInserts(spans: &mut Vec<Span>) {
        // IntList.get returns boxed Integers. The original compares their
        // identities; the default JDK integer cache covers -128 through 127.
        for i in (1..spans.len()).rev() {
            let right = spans[i];
            if (-128..=127).contains(&right.column) && spans[i - 1].column == right.column {
                spans[i - 1].length += right.length;
                spans.remove(i);
            }
        }
    }
    fn consolidateInserts(spans: &mut Vec<Span>) {
        let n = spans.len();
        if n <= 1 {
            return;
        }
        // Later values replace earlier ones at duplicate columns.
        spans.dedup_by(|b, a| {
            if b.column == a.column {
                *a = *b;
                true
            } else {
                false
            }
        });
        if n < 5 {
            return;
        }
        // Int2ObjectOpenHashMap.values(): zero key first, then descending
        // occupied slots. At most n distinct keys, default load factor .75.
        let cap = (n * 4).div_ceil(3).next_power_of_two();
        let mut slots = vec![None; cap];
        let mut zero = None;
        for s in spans.drain(..) {
            if s.column == 0 {
                zero = Some(s);
                continue;
            }
            let h = (s.column as u32).wrapping_mul(0x9e3779b9);
            let mut p = ((h ^ (h >> 16)) as usize) & (cap - 1);
            while slots[p].is_some() {
                p = (p + 1) & (cap - 1)
            }
            slots[p] = Some(s)
        }
        spans.extend(zero);
        spans.extend(slots.into_iter().rev().flatten());
    }
}

impl<'a> Element<'a> {
    pub fn read(&self) -> &'a SAMRecord {
        self.read
    }
    pub fn row(&self) -> i32 {
        self.row as i32
    }
    pub fn minColumn(&self) -> i32 {
        self.data.minColumn
    }
    pub fn maxColumn(&self) -> i32 {
        self.data.maxColumn
    }
    pub fn baseAt(&self, column: i32) -> HtsResult<u8> {
        self.bases
            .get(column as usize)
            .copied()
            .ok_or_else(|| arrayBounds(column, self.bases.len()))
    }
    pub fn qualAt(&self, column: i32) -> HtsResult<u8> {
        self.quals
            .get(column as usize)
            .copied()
            .ok_or_else(|| arrayBounds(column, self.quals.len()))
    }
    pub fn insertAt(&self, column: i32) -> Option<Insert<'a>> {
        self.data
            .inserts
            .iter()
            .find(|s| s.column == column)
            .map(|&span| Insert {
                read: self.read,
                span,
            })
    }
    pub fn inserts(&self) -> Vec<Insert<'a>> {
        self.data
            .inserts
            .iter()
            .map(|&span| Insert {
                read: self.read,
                span,
            })
            .collect()
    }
    pub fn insertsInRange(&self, first: i32, last: i32) -> Vec<Insert<'a>> {
        if last < first {
            return Vec::new();
        }
        self.data
            .inserts
            .iter()
            .skip_while(|s| s.column < first)
            .take_while(|s| s.column <= last)
            .map(|&span| Insert {
                read: self.read,
                span,
            })
            .collect()
    }
    pub fn hasInsertAt(&self, column: i32) -> bool {
        self.insertAt(column).is_some()
    }
    pub fn insertSize(&self, column: i32) -> usize {
        self.insertAt(column).map_or(0, |i| i.length())
    }
    pub fn copyInsertBases(
        &self,
        column: i32,
        dest: &mut [u8],
        offset: i32,
        maxLength: i32,
    ) -> HtsResult<usize> {
        self.copyInsert(column, dest, offset, maxLength, false)
    }
    pub fn copyInsertQuals(
        &self,
        column: i32,
        dest: &mut [u8],
        offset: i32,
        maxLength: i32,
    ) -> HtsResult<usize> {
        self.copyInsert(column, dest, offset, maxLength, true)
    }
    fn copyInsert(
        &self,
        column: i32,
        dest: &mut [u8],
        offset: i32,
        max: i32,
        qual: bool,
    ) -> HtsResult<usize> {
        validIndex(offset, dest.len())?;
        validIndex(offset.wrapping_add(max), dest.len())?;
        if max == 0 {
            return Ok(0);
        }
        let Some(insert) = self.insertAt(column) else {
            return Ok(0);
        };
        if max < 0 {
            return Err(illegal("the requested max-length cannot be negative"));
        }
        insert.copy(0, dest, offset as usize, max as usize, qual, b'N')
    }
    pub fn insertBasesAt(&self, column: i32) -> HtsResult<Option<Vec<u8>>> {
        self.insertAt(column)
            .map(|insert| insert.bases())
            .transpose()
    }
    pub fn insertQualsAt(&self, column: i32) -> HtsResult<Option<Vec<u8>>> {
        self.insertAt(column)
            .map(|insert| insert.quals())
            .transpose()
    }
}
impl Insert<'_> {
    pub fn column(&self) -> i32 {
        self.span.column
    }
    pub fn length(&self) -> usize {
        self.span.length
    }
    fn copy(
        &self,
        offset: usize,
        dest: &mut [u8],
        destOffset: usize,
        max: usize,
        qualities: bool,
        pad: u8,
    ) -> HtsResult<usize> {
        let data = if qualities {
            self.read.getBaseQualities()
        } else {
            self.read.getReadBases()
        };
        let len = max.min(self.span.length);
        let copied = copyRead(
            data.unwrap_or_default(),
            self.span.offset.saturating_add(offset),
            dest,
            destOffset,
            len,
        )?;
        if copied < len {
            if destOffset > dest.len() || len > dest.len() - destOffset {
                return Err(bounds(destOffset.saturating_add(len) as i32, dest.len()));
            }
            dest[destOffset + copied..destOffset + len].fill(pad);
        }
        Ok(len)
    }
    pub fn bases(&self) -> HtsResult<Vec<u8>> {
        let mut dst = vec![0; self.length()];
        self.copy(0, &mut dst, 0, self.length(), false, b'N')?;
        Ok(dst)
    }
    pub fn quals(&self) -> HtsResult<Vec<u8>> {
        let mut dst = vec![0; self.length()];
        self.copy(0, &mut dst, 0, self.length(), true, NO_BQ)?;
        Ok(dst)
    }
    pub fn copyBases(
        &self,
        offset: usize,
        dest: &mut [u8],
        destOffset: usize,
        maxLength: usize,
    ) -> HtsResult<usize> {
        self.copy(offset, dest, destOffset, maxLength, false, b'N')
    }
    pub fn copyQuals(
        &self,
        offset: usize,
        dest: &mut [u8],
        destOffset: usize,
        maxLength: usize,
    ) -> HtsResult<usize> {
        // Unlike quals(), the original copyQuals pads with the base 'N'.
        self.copy(offset, dest, destOffset, maxLength, true, b'N')
    }
    pub fn hashCode(&self) -> i32 {
        let data = self.read.getReadBases().unwrap_or_default();
        if data.len() <= self.span.offset {
            return 0;
        }
        (0..self.length()).fold(1i32, |h, i| {
            let b = data.get(self.span.offset + i).copied().unwrap_or(b'N') as i8;
            h.wrapping_mul(31).wrapping_add(i32::from(b))
        })
    }
    pub fn equals(&self, other: &Self) -> HtsResult<bool> {
        if std::ptr::eq(self.read, other.read) && self.span.column == other.span.column {
            return Ok(true);
        }
        Ok(self.length() == other.length()
            && self.hashCode() == other.hashCode()
            && self.bases()? == other.bases()?
            && self.quals()? == other.quals()?)
    }
    pub fn toString(&self) -> HtsResult<String> {
        Ok(format!(
            "{}/{}",
            String::from_utf8_lossy(&self.bases()?),
            String::from_utf8_lossy(&self.quals()?)
        ))
    }
}
