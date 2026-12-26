//! Local, single-fragment VCF2TileDBLoader for the germline layout.
//! Input callback supplies complete, newline terminated VCF records per
//! callset. An empty block means EOF. No source array is needed.
use super::load_operators::LoaderArrayWriter;
use crate::genomicsdb::{
    array_metadata::{define_array, finish_array},
    variant_array_schema::germline_array_schema,
    variant_storage_manager::{FragmentWriter, VariantArrayCellWriter},
};
use crate::vcf::vcf2binary::{EncodedCell, RecordScratch, VCF2Binary};
use rugatk_tiledb::array::array_schema::ArraySchema;
use std::{
    cmp::Reverse,
    collections::{binary_heap::PeekMut, BinaryHeap},
    io,
    path::{Path, PathBuf},
};

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

pub struct ImportPlan {
    path: PathBuf,
    schema: ArraySchema,
    contig: String,
    converter: VCF2Binary,
    begin: i64,
    end: i64,
    rows: usize,
}

#[derive(Default)]
struct Input {
    block: String,
    cursor: usize,
    cell: EncodedCell,
    last: Option<i64>,
    end: i64,
}

impl ImportPlan {
    /// Use the merged sequence dictionary and the original one-based range.
    /// The caller has checked the header's field layout before this point.
    pub fn new(
        workspace: &Path,
        dictionary: &[(String, i32)],
        interval: &(String, i32, i32),
        rows: usize,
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
        let schema = germline_array_schema(&path)?;
        Ok(Self {
            path,
            schema,
            contig: contig.clone(),
            converter: VCF2Binary::new(offset, true)?,
            begin,
            end,
            rows,
        })
    }

    pub fn load(
        &self,
        mut read: impl FnMut(usize, &mut String) -> io::Result<()>,
    ) -> io::Result<()> {
        let directory = define_array(&self.path, &self.schema.serialize())?;
        let mut fragment = FragmentWriter::create(&directory, &self.schema)?;
        #[cfg(feature = "fast-deflate")]
        fragment.enable_fast_deflate(self.rows)?;
        let mut batch = VariantArrayCellWriter::new(&self.schema, |fixed, vars| {
            fragment.write_tile(fixed, vars)
        })?;
        let mut writer = LoaderArrayWriter::with_rows(self.rows);
        let mut scratch = RecordScratch::default();
        let mut input: Vec<Input> = (0..self.rows).map(|_| Input::default()).collect();
        let mut heads = Vec::with_capacity(self.rows);
        let mut next = |row: usize, src: &mut Input| -> io::Result<Option<i64>> {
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
            let (col, end) = self.converter.convert_record_to_binary(
                row as i64,
                self.contig.as_bytes(),
                &bytes[..n],
                &[("LowQual", 1)],
                &mut scratch,
                &mut src.cell,
            )?;
            if col > self.end || src.last.is_some_and(|p| p >= col) {
                return Err(invalid("Invalid position or unsorted VCF stream"));
            }
            src.last = Some(col);
            src.end = end;
            src.cursor += n + 1;
            Ok(Some(col))
        };
        for (row, src) in input.iter_mut().enumerate() {
            if let Some(col) = next(row, src)? {
                heads.push(Reverse((col, row)));
            }
        }
        let mut queue = BinaryHeap::from(heads);
        let mut sink =
            |row, col, end, data: &EncodedCell| batch.write_cell_sorted(row, col, end, data);
        // LoaderOperatorBase::handle_intervals_spanning_partition_begin.
        // Only the latest record of each row at the boundary can survive.
        let mut prefix: Vec<Option<(i64, usize, i64, EncodedCell)>> =
            (0..self.rows).map(|_| None).collect();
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
        writer.finish(&mut sink)?;
        batch.finish()?;
        fragment.finalize()?;
        finish_array(&self.path, self.begin, self.end, self.rows)
    }
}
