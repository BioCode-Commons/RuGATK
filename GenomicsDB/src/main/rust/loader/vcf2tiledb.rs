//! Local VCF2TileDBLoader. Each nonempty batch produces a single fragment.
//! Input callback supplies complete, newline terminated VCF records per
//! callset. An empty block means EOF. No source array is needed.
use super::load_operators::LoaderArrayWriter;
use crate::genomicsdb::{
    array_metadata::{define_array, finish_batch, next_fragment},
    variant_array_schema::germline_array_schema,
    variant_storage_manager::{FragmentWriter, ProjectedCellWriter, VariantArrayCellWriter},
    vid_mapper::ImportLayout,
};
use crate::vcf::vcf2binary::{
    EncodedCell, ProjectedCell, ProjectedScratch, RecordScratch, VCF2Binary,
};
use rugatk_tiledb::array::array_schema::ArraySchema;
use std::{
    cmp::Reverse,
    collections::{binary_heap::PeekMut, BinaryHeap},
    io,
    path::{Path, PathBuf},
    sync::Arc,
};

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

pub struct ImportPlan {
    path: PathBuf,
    schema: ArraySchema,
    projection: Option<Arc<ImportLayout>>,
    contig: String,
    converter: VCF2Binary,
    begin: i64,
    end: i64,
    rows: usize,
}

#[derive(Default)]
struct Input<T> {
    block: String,
    cursor: usize,
    cell: T,
    last: Option<i64>,
    end: i64,
}

impl ImportPlan {
    /// TileDB WriteState keeps one stream for every attribute, a payload
    /// stream for each variable-length attribute, and one for coordinates.
    /// It closes these streams before writing the index and fragment marker.
    pub fn open_fragment_files(&self) -> usize {
        let n = self.schema.attributes().len();
        n + (0..n).filter(|&id| self.schema.var_size(id)).count() + 1
    }

    /// Use the merged sequence dictionary and the original one-based range.
    /// The caller has checked the header's field layout before this point.
    pub fn new(
        workspace: &Path,
        dictionary: &[(String, i32)],
        interval: &(String, i32, i32),
        rows: usize,
    ) -> io::Result<Self> {
        Self::for_partition(workspace, dictionary, interval, rows, None)
    }

    pub fn next_partition(
        &self,
        dictionary: &[(String, i32)],
        interval: &(String, i32, i32),
    ) -> io::Result<Self> {
        let workspace = self
            .path
            .parent()
            .ok_or_else(|| invalid("Missing GenomicsDB workspace"))?;
        Self::for_partition(workspace, dictionary, interval, self.rows, Some(self))
    }

    fn for_partition(
        workspace: &Path,
        dictionary: &[(String, i32)],
        interval: &(String, i32, i32),
        rows: usize,
        first: Option<&Self>,
    ) -> io::Result<Self> {
        let (contig, start, stop) = interval;
        if !workspace.is_absolute()
            || contig.is_empty()
            || contig.contains(['$', '/', '\\', '\0'])
            || *start < 1
            || stop < start
            || rows == 0
            || rows > i32::MAX as usize
        {
            return Err(invalid("Invalid workspace, range or sample count"));
        }
        let mut offset = 0i64;
        let mut found = false;
        for (name, len) in dictionary {
            if *len <= 0 {
                return Err(invalid("Invalid sequence length"));
            }
            if name == contig {
                if stop > len {
                    return Err(invalid("Interval outside contig"));
                }
                found = true;
                break;
            }
            offset = offset
                .checked_add(i64::from(*len))
                .ok_or_else(|| invalid("Sequence dictionary overflow"))?;
        }
        if !found {
            return Err(invalid("Unknown reference contig"));
        }
        let begin = offset
            .checked_add(i64::from(*start) - 1)
            .ok_or_else(|| invalid("Column overflow"))?;
        let end = offset
            .checked_add(i64::from(*stop) - 1)
            .ok_or_else(|| invalid("Column overflow"))?;
        let path = workspace.join(format!("{contig}${start}${stop}"));
        let (schema, projection) =
            match first.and_then(|p| p.projection.as_ref().map(|layout| (&p.schema, layout))) {
                Some((first_schema, layout)) => (
                    layout.schema_for(&path, first_schema)?,
                    Some(Arc::clone(layout)),
                ),
                None => (germline_array_schema(&path)?, None),
            };
        Ok(Self {
            path,
            schema,
            projection,
            contig: contig.clone(),
            converter: VCF2Binary::new(offset, true)?,
            begin,
            end,
            rows,
        })
    }

    pub fn with_vid_map(mut self, vid_map: &str) -> io::Result<Self> {
        let (layout, schema) = ImportLayout::from_vid_map(&self.path, vid_map)?;
        self.schema = schema;
        self.projection = Some(Arc::new(layout));
        Ok(self)
    }

    pub fn load(&self, read: impl FnMut(usize, &mut String) -> io::Result<()>) -> io::Result<()> {
        self.load_batch(0, self.rows, read)
    }

    /// Stream indexes are local to a batch. Stored cell coordinates and
    /// row metadata use the callset's global sample indexes.
    pub fn load_batch(
        &self,
        base: usize,
        rows: usize,
        mut read: impl FnMut(usize, &mut String) -> io::Result<()>,
    ) -> io::Result<()> {
        if rows == 0 || base >= self.rows || rows > self.rows - base {
            return Err(invalid("Invalid GenomicsDB batch row bounds"));
        }
        let directory = if base == 0 {
            define_array(&self.path, &self.schema.serialize())?
        } else {
            next_fragment(&self.path, &self.schema.serialize())?
        };
        // TileDB does not publish a fragment when all indexed streams
        // are empty. Probe in callset order and move the first nonempty
        // block into the merge without reopening or rereading its stream.
        let mut first = 0;
        let mut block = String::new();
        while first < rows {
            read(first, &mut block)?;
            if !block.is_empty() {
                break;
            }
            first += 1;
        }
        if first == rows {
            return finish_batch(&self.path, self.begin, self.end, base, rows);
        }
        let mut fragment = FragmentWriter::create(&directory, &self.schema)?;
        #[cfg(feature = "fast-deflate")]
        fragment.enable_fast_deflate(rows)?;
        if let Some(layout) = &self.projection {
            let mut batch = ProjectedCellWriter::new(&self.schema)?;
            let mut scratch = ProjectedScratch::default();
            self.load_records::<ProjectedCell>(
                rows,
                (first, block),
                read,
                |row, line, cell| {
                    self.converter.convert_projected_record(
                        row,
                        self.contig.as_bytes(),
                        line,
                        layout,
                        &mut scratch,
                        cell,
                    )
                },
                |row, col, end, cell| {
                    batch.write_cell_sorted(base as i64 + row, col, end, cell, &mut fragment)
                },
            )?;
            batch.flush(&mut fragment)?;
        } else {
            let mut batch = VariantArrayCellWriter::new(&self.schema, |fixed, vars| {
                fragment.write_tile(fixed, vars)
            })?;
            let mut scratch = RecordScratch::default();
            self.load_records::<EncodedCell>(
                rows,
                (first, block),
                read,
                |row, line, cell| {
                    self.converter.convert_record_to_binary(
                        row,
                        self.contig.as_bytes(),
                        line,
                        &[("LowQual", 1)],
                        &mut scratch,
                        cell,
                    )
                },
                |row, col, end, cell| batch.write_cell_sorted(base as i64 + row, col, end, cell),
            )?;
            batch.finish()?;
        }
        fragment.finalize()?;
        finish_batch(&self.path, self.begin, self.end, base, rows)
    }

    // Choose the conversion path once per import. Monomorphizing the
    // merge loop avoids per-record dispatch on the resolved VID layout.
    fn load_records<T: Default>(
        &self,
        rows: usize,
        (first, block): (usize, String),
        mut read: impl FnMut(usize, &mut String) -> io::Result<()>,
        mut convert: impl FnMut(i64, &[u8], &mut T) -> io::Result<(i64, i64)>,
        mut sink: impl FnMut(i64, i64, i64, &T) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut writer = LoaderArrayWriter::with_rows(rows);
        let mut input: Vec<Input<T>> = (0..rows).map(|_| Input::default()).collect();
        input[first].block = block;
        let mut heads = Vec::with_capacity(rows);
        let mut next = |row: usize, src: &mut Input<T>| -> io::Result<Option<i64>> {
            if src.cursor == src.block.len() {
                src.block.clear();
                read(row, &mut src.block)?;
                src.cursor = 0;
                if src.block.is_empty() {
                    return Ok(None);
                }
            }
            let bytes = &src.block.as_bytes()[src.cursor..];
            let n = bytes
                .iter()
                .position(|&c| c == b'\n')
                .ok_or_else(|| invalid("Incomplete VCF block"))?;
            let (col, end) = convert(row as i64, &bytes[..n], &mut src.cell)?;
            if col > self.end || src.last.is_some_and(|p| p >= col) {
                return Err(invalid("Invalid position or unsorted VCF stream"));
            }
            src.last = Some(col);
            src.end = end;
            src.cursor += n + 1;
            Ok(Some(col))
        };
        for (row, src) in input.iter_mut().enumerate().skip(first) {
            if let Some(col) = next(row, src)? {
                heads.push(Reverse((col, row)));
            }
        }
        let mut queue = BinaryHeap::from(heads);
        // LoaderOperatorBase::handle_intervals_spanning_partition_begin.
        // Only the latest record of each row at the boundary can survive.
        let mut prefix: Vec<Option<(i64, usize, i64, T)>> = (0..rows).map(|_| None).collect();
        let mut first = true;
        while let Some(mut head) = queue.peek_mut() {
            let Reverse((col, row)) = *head;
            if col > self.begin {
                break;
            }
            let src = &mut input[row];
            if first && src.end < self.begin {
                return Err(invalid("First cell ends before partition"));
            }
            first = false;
            prefix[row] = if src.end >= self.begin {
                Some((col, row, src.end, std::mem::take(&mut src.cell)))
            } else {
                None
            };
            if let Some(p) = next(row, src)? {
                *head = Reverse((p, row));
            } else {
                PeekMut::pop(head);
            }
        }
        let mut keep = prefix.into_iter().flatten().collect::<Vec<_>>();
        if keep.is_empty() && queue.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "Empty GenomicsDB partition",
            ));
        }
        keep.sort_unstable_by_key(|v| (v.0, v.1));
        for (col, row, end, cell) in keep {
            writer.operate(row as i64, col, end, cell, &mut sink)?;
        }
        // A new record for this row can only move down the heap. Updating
        // the root sifts once, and only EOF actually removes a sample.
        while let Some(mut head) = queue.peek_mut() {
            let Reverse((col, row)) = *head;
            let src = &mut input[row];
            writer.operate(
                row as i64,
                col,
                src.end,
                std::mem::take(&mut src.cell),
                &mut sink,
            )?;
            if let Some(p) = next(row, src)? {
                *head = Reverse((p, row));
            } else {
                PeekMut::pop(head);
            }
        }
        writer.finish(&mut sink)
    }
}
