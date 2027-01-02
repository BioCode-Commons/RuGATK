//! Local, row-partitioned VariantQueryProcessor. Coordinates on disk are
//! zero-based genome columns. All operator-facing positions are 1-based.
use super::{
    query_metadata::{read_query_metadata, QueryMetadata, QueryMetadataCache},
    variant_storage_manager::{VariantArray, VariantStorageManager},
};
use crate::query_operations::{
    broad_combined_gvcf::{bcf::BcfWriter, write_record_with_info_depth},
    variant_operations::{contains_deletion_or_mnv, merge_with_fields, MergeScratch, Site},
};
use std::{
    cmp::Reverse,
    collections::{binary_heap::PeekMut, BinaryHeap},
    fs::{self, File},
    io::{self, ErrorKind, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

#[derive(Default)]
pub struct Call {
    pub start: i64,
    pub end: i64,
    data: Vec<u8>,
    offsets: Vec<usize>,
    deletion: bool,
    simple: bool,
}

impl Call {
    pub fn field(&self, id: usize) -> &[u8] {
        if id + 1 >= self.offsets.len() {
            return &[];
        }
        &self.data[self.offsets[id]..self.offsets[id + 1]]
    }
    pub fn int(&self, id: usize) -> Option<i32> {
        self.ints(id)
            .next()
            .filter(|&n| n != i32::MAX && n != i32::MIN)
    }
    pub fn ints(&self, id: usize) -> impl ExactSizeIterator<Item = i32> + '_ {
        self.field(id)
            .chunks_exact(4)
            .map(|p| i32::from_le_bytes(p.try_into().unwrap()))
    }
    // Match BlockOperator::validate exactly. Anything with additional
    // fields, a noncanonical base or an unusual GT goes to the full operator.
    fn reference_depth(&self) -> Option<u32> {
        if self.field(2) != b"&"
            || !matches!(self.field(1), b"A" | b"C" | b"G" | b"T")
            || [3, 5, 10, 11, 15, 20, 21]
                .iter()
                .any(|&i| !self.field(i).is_empty())
            || [4, 7, 8, 9, 12, 14]
                .iter()
                .any(|&i| self.field(i) != f32::MAX.to_le_bytes())
            || [6, 13, 23, 24]
                .iter()
                .any(|&i| self.ints(i).any(|v| v != i32::MAX))
            || !(self.ints(18).eq([0, 0, 0]) || self.ints(18).eq([-1, 0, -1]))
            || self.field(22).len() != 12
            || self.ints(22).any(|v| v < 0 || v == i32::MAX)
            || self.int(16)? < 0
            || self.int(17)? < 0
        {
            return None;
        }
        self.int(19)?.try_into().ok()
    }
}

struct Column {
    width: usize,
    variable: bool,
    fixed: Vec<u8>,
    values: Vec<u8>,
    offsets: Vec<usize>,
    origin: usize,
}
impl Column {
    fn index(&mut self) -> io::Result<()> {
        self.offsets.clear();
        let mut previous = 0;
        for p in self.fixed.chunks_exact(8) {
            let absolute = usize::try_from(u64::from_le_bytes(p.try_into().unwrap()))
                .map_err(|_| invalid("Offset overflow"))?;
            let at = absolute
                .checked_sub(self.origin)
                .ok_or_else(|| invalid("Invalid variable field offset"))?;
            if (self.offsets.is_empty() && at != 0) || at < previous || at > self.values.len() {
                return Err(invalid("Unordered or out-of-range variable field"));
            }
            self.offsets.push(at);
            previous = at;
        }
        self.offsets.push(self.values.len());
        Ok(())
    }
    #[inline]
    fn get(&self, i: usize) -> &[u8] {
        if self.variable {
            &self.values[self.offsets[i]..self.offsets[i + 1]]
        } else {
            &self.fixed[i * self.width..(i + 1) * self.width]
        }
    }
}

fn i64_at(bytes: &[u8]) -> i64 {
    i64::from_le_bytes(bytes[..8].try_into().unwrap())
}

// Walk back to the last forward cell of each row at the left edge.
// A duplicate END marker is not a new record. Later starts in a row
// supersede earlier intervals, even when the old END was greater.
fn first_tile(array: &VariantArray, lo: i64, end_column: usize) -> io::Result<usize> {
    let book = array.book_keeping();
    let next = book.bounding_coords.partition_point(|b| b[1] <= lo);
    if next <= 1 {
        return Ok(0);
    }
    let mut coords = array.begin(array.get_array_schema().attributes().len(), false)?;
    let mut ends = array.begin(end_column, false)?;
    let (mut xy, mut stop) = (Vec::new(), Vec::new());
    let mut seen = vec![false; array.rows.len()];
    let mut remaining = seen.len();
    for tile in (0..next).rev() {
        coords.read_tile(tile, &mut xy)?;
        ends.read_tile(tile, &mut stop)?;
        for (pair, end) in xy.chunks_exact(16).zip(stop.chunks_exact(8)).rev() {
            let col = i64_at(&pair[8..]);
            if col > lo || col > i64_at(end) {
                continue;
            }
            let row = (i64_at(pair) as usize)
                .checked_sub(array.rows.start)
                .ok_or_else(|| invalid("Unmapped GenomicsDB row"))?;
            let slot = seen
                .get_mut(row)
                .ok_or_else(|| invalid("Unmapped GenomicsDB row"))?;
            if !*slot {
                *slot = true;
                remaining -= 1;
                if remaining == 0 {
                    return Ok(tile);
                }
            }
        }
    }
    Ok(0)
}

struct Active {
    calls: Vec<Option<Call>>,
    recycled: Vec<Call>,
    pos: i64,
}
impl Active {
    fn put<const LOCI_ONLY: bool>(
        &mut self,
        row: usize,
        start: i64,
        end: i64,
        cols: &[Column],
        slots: &[Option<usize>],
        i: usize,
        compact: Option<&[usize]>,
    ) -> io::Result<()> {
        let slot = self
            .calls
            .get_mut(row)
            .ok_or_else(|| invalid("Unmapped GenomicsDB row"))?;
        if let Some(old) = slot.as_ref() {
            if old.end >= start && !old.deletion && old.field(2) != b"&" {
                return Err(invalid("Overlapping non-reference GenomicsDB calls"));
            }
        }
        let call = slot.get_or_insert_with(|| self.recycled.pop().unwrap_or_default());
        call.start = start;
        call.end = end;
        call.data.clear();
        // Site-only visitors need END, REF and ALT for spanning deletions.
        // Keep tile integrity checks on every column, but omit INFO and FORMAT.
        let projected = if LOCI_ONLY { &slots[..3] } else { slots };
        // A recycled call has the same projection for this scan. Keep
        // the initial zero and overwrite every subsequent field boundary.
        if call.offsets.len() != projected.len() + 1 {
            call.offsets.resize(projected.len() + 1, 0);
        }
        for (end, &id) in call.offsets[1..].iter_mut().zip(projected) {
            if let Some(id) = id {
                let data = cols[id].get(i);
                // Inline the common small copies. Offsets still include
                // empty values and missing slots, in projection order.
                match data.len() {
                    4 => call.data.extend_from_slice(&data[..4]),
                    8 => call.data.extend_from_slice(&data[..8]),
                    1 => call.data.push(data[0]),
                    0 => {}
                    12 => call.data.extend_from_slice(&data[..12]),
                    _ => call.data.extend_from_slice(data),
                }
            }
            *end = call.data.len();
        }
        call.deletion = contains_deletion_or_mnv(call);
        call.simple = !LOCI_ONLY
            && compact.is_some_and(|fields| {
                call.reference_depth().is_some()
                    && fields.iter().all(|&id| call.field(id) == f32::MAX.to_le_bytes())
            });
        Ok(())
    }
    fn handle_gvcf_ranges(
        &mut self,
        until: i64,
        emit: &mut impl FnMut(i64, i64, &[Option<Call>]) -> io::Result<()>,
    ) -> io::Result<()> {
        while self.pos < until {
            let mut end = until - 1;
            let mut found = false;
            for c in self.calls.iter().flatten() {
                found = true;
                if c.deletion {
                    end = self.pos;
                    break;
                }
                end = end.min(c.end);
            }
            if !found {
                self.pos = until;
                break;
            }
            emit(self.pos, end, &self.calls)?;
            for slot in &mut self.calls {
                if slot.as_ref().is_some_and(|c| c.end == end) {
                    self.recycled.push(slot.take().unwrap());
                }
            }
            self.pos = end + 1;
        }
        Ok(())
    }
}

use rugatk_tiledb::fragment::read_state::ReadState;

/// A cursor retains one decoded tile. Batches are merged on (column,row),
/// never on fragment creation order or on the first tile's upper bound.
struct FragmentCursor<'a> {
    array: &'a VariantArray,
    readers: Vec<(ReadState<'a>, Option<ReadState<'a>>)>,
    cols: Vec<Column>,
    until: i64,
    next_tile: usize,
    cell: usize,
    count: usize,
    previous: Option<(i64, i64)>,
}

impl<'a> FragmentCursor<'a> {
    fn new(array: &'a VariantArray, lo: i64, hi: i64, end_column: usize) -> io::Result<Self> {
        let schema = array.get_array_schema();
        let coords = schema.attributes().len();
        let book = array.book_keeping();
        let first = first_tile(array, lo, end_column)?;
        let mut cols = Vec::new();
        let mut readers = Vec::new();
        for id in 0..=coords {
            let variable = schema.var_size(id);
            let origin = if variable {
                book.tile_var_sizes[id][..first]
                    .iter()
                    .try_fold(0usize, |n, &v| n.checked_add(v))
                    .ok_or_else(|| invalid("Offset overflow"))?
            } else {
                0
            };
            cols.push(Column {
                width: schema.cell_size(id)?,
                variable,
                origin,
                fixed: Vec::new(),
                values: Vec::new(),
                offsets: Vec::new(),
            });
            readers.push((
                array.begin(id, false)?,
                if variable {
                    Some(array.begin(id, true)?)
                } else {
                    None
                },
            ));
        }
        Ok(Self {
            array,
            readers,
            cols,
            until: hi,
            next_tile: first,
            cell: 0,
            count: 0,
            previous: None,
        })
    }

    #[inline]
    fn next(&mut self) -> io::Result<Option<(i64, i64, usize)>> {
        if self.cell == self.count {
            let tile = self.next_tile;
            let book = self.array.book_keeping();
            if tile == book.tile_num() || book.bounding_coords[tile][1] > self.until {
                return Ok(None);
            }
            self.cell = 0;
            self.count = book.cell_num(tile)?;
            self.next_tile += 1;
            if self.count == 0 {
                return Err(invalid("Empty GenomicsDB tile"));
            }
            for ((fixed, payload), col) in self.readers.iter_mut().zip(&mut self.cols) {
                fixed.read_tile(tile, &mut col.fixed)?;
                if let Some(r) = payload {
                    r.read_tile(tile, &mut col.values)?;
                    col.index()?;
                    col.origin = col
                        .origin
                        .checked_add(col.values.len())
                        .ok_or_else(|| invalid("Offset overflow"))?;
                }
            }
        }
        let i = self.cell;
        self.cell += 1;
        let pair = self.cols[self.cols.len() - 1].get(i);
        let row = i64_at(pair);
        let col = i64_at(&pair[8..]);
        if col > self.until {
            return Ok(None);
        }
        if !self.array.rows.contains(&(row as usize))
            || self.previous.is_some_and(|p| p > (col, row))
        {
            return Err(invalid("Unsorted GenomicsDB fragment"));
        }
        self.previous = Some((col, row));
        Ok(Some((col, row, i)))
    }
}

fn scan_and_operate<const LOCI_ONLY: bool>(
    arrays: &[VariantArray],
    meta: &QueryMetadata,
    start: i64,
    end: i64,
    compact: Option<&[usize]>,
    mut emit: impl FnMut(i64, i64, &[Option<Call>]) -> io::Result<()>,
) -> io::Result<()> {
    let Some(first) = arrays.first() else {
        return Ok(());
    };
    let slots = meta.fields.bind(first.get_array_schema())?;
    let end_column = slots[0].ok_or_else(|| invalid("Missing END column"))?;
    let offset = meta.contig_offset;
    let lo = offset
        .checked_add(start - 1)
        .ok_or_else(|| invalid("Query position overflow"))?;
    let hi = offset
        .checked_add(end - 1)
        .ok_or_else(|| invalid("Query position overflow"))?;
    let mut active = Active {
        calls: (0..meta.samples).map(|_| None).collect(),
        pos: start,
        recycled: Vec::new(),
    };
    let mut visit = |cols: &[Column], (col, row, i): (i64, i64, usize)| -> io::Result<()> {
        let stop = i64_at(cols[end_column].get(i));
        if stop < col {
            return Ok(());
        }
        if stop < lo {
            let slot = active
                .calls
                .get_mut(row as usize)
                .ok_or_else(|| invalid("Unmapped GenomicsDB row"))?;
            if let Some(old) = slot.take() {
                active.recycled.push(old);
            }
            return Ok(());
        }
        if col < offset || stop - offset >= i64::from(meta.contig_length) {
            return Err(invalid("GenomicsDB call outside contig"));
        }
        let pos = col - offset + 1;
        if pos > active.pos {
            active.handle_gvcf_ranges(pos, &mut emit)?;
        }
        active.put::<LOCI_ONLY>(
            row as usize,
            pos,
            stop - offset + 1,
            cols,
            &slots,
            i,
            compact,
        )
    };
    if arrays.len() == 1 {
        let mut cursor = FragmentCursor::new(first, lo, hi, end_column)?;
        while let Some(key) = cursor.next()? {
            visit(&cursor.cols, key)?;
        }
    } else {
        let mut cursors = Vec::with_capacity(arrays.len());
        let mut heads = Vec::with_capacity(arrays.len());
        for array in arrays {
            let mut cursor = FragmentCursor::new(array, lo, hi, end_column)?;
            if let Some(cell) = cursor.next()? {
                heads.push(Reverse((cell, cursors.len())));
                cursors.push(cursor);
            }
        }
        let mut queue = BinaryHeap::from(heads);
        while let Some(mut head) = queue.peek_mut() {
            let Reverse((cell, index)) = *head;
            let cursor = &mut cursors[index];
            visit(&cursor.cols, cell)?;
            if let Some(next) = cursor.next()? {
                *head = Reverse((next, index));
            } else {
                PeekMut::pop(head);
            }
        }
    }
    active.handle_gvcf_ranges(end + 1, &mut emit)
}

// Cache reference bytes, not a copy of the whole FASTA or queried interval.
struct Reference {
    file: File,
    origin: u64,
    bases: u64,
    width: u64,
    window: Vec<u8>,
    first: u64,
}
impl Reference {
    fn open(path: &Path, contig: &str, length: i32) -> io::Result<Self> {
        let mut index = path.as_os_str().to_owned();
        index.push(".fai");
        let text = fs::read_to_string(index)?;
        let mut fields = text
            .lines()
            .map(|line| line.split('\t'))
            .find(|f| f.clone().next() == Some(contig))
            .ok_or_else(|| invalid("Contig absent from FASTA"))?;
        fields.next();
        let mut number = || {
            fields
                .next()
                .and_then(|s| s.parse::<u64>().ok())
                .ok_or_else(|| invalid("Invalid FASTA index"))
        };
        let (n, origin, bases, width) = (number()?, number()?, number()?, number()?);
        if n != length as u64 || bases == 0 || width < bases || width - bases > 2 {
            return Err(invalid("Inconsistent FASTA index"));
        }
        let mut file = File::open(path)?;
        let mut magic = [0; 2];
        file.read_exact(&mut magic)?;
        if magic == [0x1f, 0x8b] {
            return Err(io::Error::new(
                ErrorKind::Unsupported,
                "Compressed FASTA requires a BGZF index reader",
            ));
        }
        Ok(Self {
            file,
            origin,
            bases,
            width,
            window: Vec::new(),
            first: 0,
        })
    }
    fn base(&mut self, pos: i64) -> io::Result<u8> {
        let zero = (pos - 1) as u64;
        let at = (zero / self.bases)
            .checked_mul(self.width)
            .and_then(|n| n.checked_add(self.origin))
            .and_then(|n| n.checked_add(zero % self.bases))
            .ok_or_else(|| invalid("FASTA offset overflow"))?;
        if at < self.first || at - self.first >= self.window.len() as u64 {
            self.file.seek(SeekFrom::Start(at))?;
            self.first = at;
            self.window.resize(64 << 10, 0);
            let n = self.file.read(&mut self.window)?;
            if n == 0 {
                return Err(invalid("Truncated FASTA"));
            }
            self.window.truncate(n);
        }
        Ok(self.window[(at - self.first) as usize])
    }
}

#[derive(Clone)]
pub struct ExportConfiguration {
    pub workspace: PathBuf,
    pub array_name: String,
    pub reference: PathBuf,
    pub max_alt: usize,
    pub max_genotypes: usize,
}
pub enum Record<'a> {
    Reference { start: i32, end: i32 },
    Vcf(&'a [u8]),
    Bcf(&'a [u8]),
}

// A compact reference span carries coordinates only. Validate every
// sample's depth when loading the call, without summing it again at
// each boundary introduced by a different sample.
fn is_reference_span(calls: &[Option<Call>], pos: i64) -> bool {
    let mut anchor = None;
    for c in calls {
        let Some(c) = c else { return false };
        if !c.simple {
            return false;
        }
        if c.start == pos {
            let base = c.field(1)[0];
            if anchor.is_some_and(|b| b != base) {
                return false;
            }
            anchor = Some(base);
        }
    }
    anchor.is_some()
}

impl ExportConfiguration {
    fn validate_partition(&self, contig: &str) -> io::Result<()> {
        if self.array_name.split_once('$').map(|v| v.0) != Some(contig)
            || self.array_name.contains(['/', '\\', '\0'])
        {
            return Err(invalid("Expected a matching GenomicsDB contig partition"));
        }
        Ok(())
    }

    pub fn metadata(&self, contig: &str) -> io::Result<QueryMetadata> {
        self.validate_partition(contig)?;
        read_query_metadata(&self.workspace, &self.array_name, contig)
    }

    pub fn metadata_for_query<'a>(
        &self, contig: &str, cache: &'a mut QueryMetadataCache,
    ) -> io::Result<&'a QueryMetadata> {
        self.validate_partition(contig)?;
        cache.load(&self.workspace, &self.array_name, contig)
    }
    /// Unlike GenomicsDBBCFGenerator, the operator can hand a validated
    /// reference span directly to a visitor. The first reference following
    /// each general call still goes through the normal lazy VCF decoder.
    pub fn visit(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
        compact: bool,
        apply: impl FnMut(Record<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        self.visit_encoded(meta, contig, start, end, compact, None, apply)
    }
    pub fn visit_encoded(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
        compact: bool,
        bcf: Option<BcfWriter>,
        apply: impl FnMut(Record<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        self.visit_encoded_with_gt(meta, contig, start, end, compact, bcf, true, apply)
    }
    pub fn visit_encoded_with_gt(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
        compact: bool,
        mut bcf: Option<BcfWriter>,
        produce_gt: bool,
        mut apply: impl FnMut(Record<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        if bcf.is_some() && meta.samples > 0x000f_ffff {
            return Err(io::Error::new(
                ErrorKind::Unsupported,
                "BCF sample count exceeds HTSJDK limit",
            ));
        }
        let Some((array, start, end)) = self.query_range(meta, contig, start, end)? else {
            return Ok(());
        };
        let mut reference = Reference::open(&self.reference, contig, meta.contig_length)?;
        let extra = &meta.fields.extra;
        // A coordinate-only span cannot carry additional values. Plan the
        // optional slots once and check their exact missing bytes on each row.
        let slots = compact.then(|| meta.fields.nullable_float_slots()).flatten();
        let compact = slots.as_deref().filter(|ids| ids.is_empty() || bcf.is_none());
        let mut out = Vec::with_capacity(2048);
        let mut scratch = MergeScratch::default();
        let mut previous = false;
        let info_depth_declared = meta.info_depth_declared;
        scan_and_operate::<false>(&array, meta, start, end, compact, |pos, stop, calls| {
            if compact.is_some() {
                let carry = previous;
                previous = is_reference_span(calls, pos);
                if previous && carry {
                    return apply(Record::Reference {
                        start: pos as i32,
                        end: stop as i32,
                    });
                }
            }
            let merged = merge_with_fields(
                calls,
                pos,
                || reference.base(pos),
                self.max_alt,
                self.max_genotypes,
                extra,
                &meta.fields.format_extra,
                &mut scratch,
            )?;
            // Mask called alleles before the decoder gets the record. This
            // preserves each sample's ploidy, phase and lazy FORMAT payload.
            if !produce_gt {
                for sample in &mut merged.samples {
                    for allele in sample.gt.iter_mut().step_by(2) {
                        *allele = -1;
                    }
                }
            }
            out.clear();
            if let Some(writer) = bcf.as_mut() {
                writer.write_record(&mut out, pos, stop, calls, merged)?;
                return apply(Record::Bcf(&out));
            }
            write_record_with_info_depth(&mut out, contig, pos, stop, calls, merged, info_depth_declared)?;
            apply(Record::Vcf(&out))
        })
    }

    /// Use the same active calls and spanning-deletion splitting as the
    /// combined record writer. A position-only consumer needs no encoding.
    pub fn visit_loci(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
        mut apply: impl FnMut(i64, i64),
    ) -> io::Result<()> {
        self.visit_sites(meta, contig, start, end, |site| {
            apply(site.start, site.end);
            Ok(())
        })
    }

    pub fn visit_sites(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
        mut apply: impl FnMut(Site<'_>) -> io::Result<()>,
    ) -> io::Result<()> {
        let Some((array, start, end)) = self.query_range(meta, contig, start, end)? else {
            return Ok(());
        };
        scan_and_operate::<true>(&array, meta, start, end, None, |pos, stop, calls| {
            apply(Site {
                calls,
                start: pos,
                end: stop,
            })
        })
    }

    fn query_range(
        &self,
        meta: &QueryMetadata,
        contig: &str,
        start: i64,
        end: i64,
    ) -> io::Result<Option<(Vec<VariantArray>, i64, i64)>> {
        if meta.contig != contig
            || meta.workspace != self.workspace
            || meta.array_name != self.array_name
        {
            return Err(invalid("Query and GenomicsDB metadata do not match"));
        }
        if start < 1 || start > end {
            return Err(invalid("Invalid query interval"));
        }
        let (_, range) = self
            .array_name
            .split_once('$')
            .ok_or_else(|| invalid("Expected a contig partition"))?;
        let (left, right) = range
            .split_once('$')
            .ok_or_else(|| invalid("Missing partition bounds"))?;
        let left = left
            .parse::<i64>()
            .map_err(|_| invalid("Invalid partition start"))?;
        let right = right
            .parse::<i64>()
            .map_err(|_| invalid("Invalid partition end"))?;
        if left < 1 || left > right {
            return Err(invalid("Invalid GenomicsDB partition bounds"));
        }
        let start = start.max(left);
        let end = end.min(i64::from(meta.contig_length)).min(right);
        if start > end {
            return Ok(None);
        }
        let storage = VariantStorageManager::new(&self.workspace, 256 << 20, 64 << 20)?;
        let array = storage.open_partition(&self.array_name, &meta.batch_ends, |schema| {
            meta.fields.bind(schema)?;
            super::query_metadata::check_column_bounds(
                &self.workspace.join(&self.array_name),
                meta.contig_offset,
                left,
                right,
            )
        })?;
        Ok((!array.is_empty()).then_some((array, start, end)))
    }
}
