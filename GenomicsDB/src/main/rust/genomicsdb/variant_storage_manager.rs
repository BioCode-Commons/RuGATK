//! Rust counterpart of the local array access in variant_storage_manager.cc.
//! Single-batch arrays and disjoint row batches of a new import are
//! supported. Incremental updates to overlapping rows are rejected.
use rugatk_tiledb::array::array_schema::ArraySchema;
use rugatk_tiledb::fragment::book_keeping::BookKeeping;
use rugatk_tiledb::fragment::read_state::{load_book_keeping, ReadState};
use rugatk_tiledb::fragment::write_state::WriteState;
use std::fs::{self, File};
use std::io::{self, ErrorKind, Read};
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[path = "compatible_export.rs"]
mod compatible_export;
pub use compatible_export::export_compatible_workspace;

fn invalid(msg: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, msg)
}

fn read_metadata(path: &Path, limit: usize) -> io::Result<Vec<u8>> {
    let file = File::open(path)?;
    let len =
        usize::try_from(file.metadata()?.len()).map_err(|_| invalid("Metadata length overflow"))?;
    if len > limit {
        return Err(invalid("Array metadata exceeds limit"));
    }
    let mut data = Vec::new();
    data.try_reserve_exact(len.saturating_add(1))
        .map_err(io::Error::other)?;
    file.take((limit as u64).saturating_add(1))
        .read_to_end(&mut data)?;
    if data.len() > limit {
        return Err(invalid("Array metadata exceeds limit"));
    }
    Ok(data)
}

pub struct VariantStorageManager {
    workspace: PathBuf,
    metadata_limit: usize,
    tile_limit: usize,
}

pub struct VariantArray {
    schema: Arc<ArraySchema>,
    book: BookKeeping,
    fragment: PathBuf,
    tile_limit: usize,
    pub(super) rows: std::ops::Range<usize>,
}

impl VariantStorageManager {
    pub fn new(workspace: &Path, metadata_limit: usize, tile_limit: usize) -> io::Result<Self> {
        if !workspace.join("__tiledb_workspace.tdb").is_file()
            || metadata_limit == 0
            || tile_limit == 0
        {
            return Err(invalid(
                "Expected a local GenomicsDB workspace and nonzero read limits",
            ));
        }
        Ok(Self {
            workspace: workspace.to_owned(),
            metadata_limit,
            tile_limit,
        })
    }

    pub fn open_array(&self, array_name: &str) -> io::Result<VariantArray> {
        self.open_partition(array_name, &[], |_| Ok(()))?
            .pop()
            .ok_or_else(|| invalid("No finalized array fragment"))
    }

    /// An import with no cells publishes its schema and metadata only.
    /// Callers allowing this case must verify the metadata and layout.
    pub(super) fn open_partition(
        &self,
        array_name: &str,
        batch_ends: &[usize],
        check_empty: impl FnOnce(&ArraySchema) -> io::Result<()>,
    ) -> io::Result<Vec<VariantArray>> {
        if array_name.is_empty()
            || matches!(array_name, "." | "..")
            || array_name.contains(['/', '\\', '\0'])
        {
            return Err(invalid("Expected a single array name"));
        }
        let path = self.workspace.join(array_name);
        let schema = ArraySchema::deserialize(&read_metadata(
            &path.join("__array_schema.tdb"),
            self.metadata_limit,
        )?)?;
        let mut fragments = Vec::new();
        for entry in fs::read_dir(&path)? {
            let entry = entry?;
            let ty = entry.file_type()?;
            if ty.is_symlink() {
                return Err(invalid("Unexpected linked array entry"));
            }
            if !ty.is_dir() || entry.file_name() == "genomicsdb_meta_dir" {
                continue;
            }
            let dir = entry.path();
            if !dir.join("__tiledb_fragment.tdb").is_file() {
                return Err(invalid("Unfinished or unknown array fragment"));
            }
            if fragments.len() >= batch_ends.len().max(1) {
                return Err(io::Error::new(
                    ErrorKind::Unsupported,
                    "Too many fragments for GenomicsDB row ranges",
                ));
            }
            fragments.push(dir);
        }
        if fragments.is_empty() {
            if !path
                .join(".__consolidation_lock")
                .symlink_metadata()?
                .is_file()
            {
                return Err(invalid("Unfinished GenomicsDB array"));
            }
            check_empty(&schema)?;
            return Ok(Vec::new());
        }
        let schema = Arc::new(schema);
        let mut arrays = Vec::with_capacity(fragments.len());
        let mut used = vec![false; batch_ends.len()];
        for fragment in fragments {
            let bytes =
                read_metadata(&fragment.join("__book_keeping.tdb.gz"), self.metadata_limit)?;
            let book = load_book_keeping(&schema, &bytes, self.metadata_limit)?;
            let rows = if batch_ends.len() <= 1 {
                0..batch_ends.first().copied().unwrap_or(usize::MAX)
            } else {
                // Empty batches produce no fragment. Match by the actual
                // sparse row envelope, never by a UUID or creation time.
                let lo = book
                    .mbrs
                    .iter()
                    .map(|r| r[0])
                    .min()
                    .ok_or_else(|| invalid("Missing GenomicsDB row bounds"))?;
                let hi = book.mbrs.iter().map(|r| r[1]).max().unwrap();
                let batch = batch_ends.partition_point(|&n| n as i64 <= lo);
                if lo < 0
                    || batch >= batch_ends.len()
                    || hi >= batch_ends[batch] as i64
                    || used[batch]
                {
                    return Err(invalid(
                        "Overlapping or invalid GenomicsDB fragment row ranges",
                    ));
                }
                used[batch] = true;
                let first = if batch == 0 { 0 } else { batch_ends[batch - 1] };
                first..batch_ends[batch]
            };
            arrays.push(VariantArray {
                schema: Arc::clone(&schema),
                book,
                fragment,
                tile_limit: self.tile_limit,
                rows,
            });
        }
        arrays.sort_unstable_by_key(|array| array.rows.start);
        Ok(arrays)
    }
}

impl VariantArray {
    pub fn get_array_schema(&self) -> &ArraySchema {
        &self.schema
    }
    pub fn book_keeping(&self) -> &BookKeeping {
        &self.book
    }
    pub fn begin(&self, id: usize, variable_data: bool) -> io::Result<ReadState<'_>> {
        ReadState::open(
            &self.fragment,
            &self.schema,
            &self.book,
            id,
            variable_data,
            self.tile_limit,
        )
    }

    /// Rebuild the fragment using decoded cells. The output writer constructs
    /// fresh bounds, offsets and index entries. No source index is copied.
    pub fn rewrite_fragment(&self, destination: &Path) -> io::Result<()> {
        self.rebuild(destination, false)
    }

    fn rebuild(&self, destination: &Path, _export: bool) -> io::Result<()> {
        let n = self.schema.attributes().len();
        let mut fixed = (0..=n)
            .map(|i| self.begin(i, false))
            .collect::<io::Result<Vec<_>>>()?;
        let mut variable = (0..n)
            .filter(|&i| self.schema.var_size(i))
            .map(|i| self.begin(i, true).map(|r| (i, r)))
            .collect::<io::Result<Vec<_>>>()?;
        let mut values = vec![Vec::new(); n + 1];
        let mut payloads = vec![Vec::new(); n];
        let mut writer = WriteState::create(destination, &self.schema)?;
        for tile in 0..self.book.tile_num() {
            for (reader, buf) in fixed.iter_mut().zip(&mut values) {
                reader.read_tile(tile, buf)?;
            }
            for (i, reader) in &mut variable {
                reader.read_tile(tile, &mut payloads[*i])?;
            }
            // Coordinates are present in every tile. The first read identifies
            // the compact writer without opening or decompressing a tile twice.
            // The legacy encoder selected levels by the batch sample count.
            #[cfg(feature = "fast-deflate")]
            if _export && tile == 0 && fixed[n].has_read_compact() {
                writer.enable_fast_deflate(self.rows.len())?;
            }
            writer.write_tile(&mut values, &payloads)?;
        }
        // Release all read cursors before allocating the complete index.
        drop((fixed, variable, values, payloads));
        writer.finalize()
    }
}

use crate::vcf::vcf2binary::{CellData, EncodedCell, Fields, ReferenceBlock};
pub use rugatk_tiledb::fragment::write_state::WriteState as FragmentWriter;

/// Accumulate the germline layout in attribute order. Reuse the tile
/// buffers after each flush. Payload offsets are absolute, even when
/// one or more intervening tiles have no values in that attribute.
pub struct VariantArrayCellWriter<F> {
    fixed: Vec<Vec<u8>>,
    payloads: Vec<Vec<u8>>,
    offsets: [u64; 25],
    widths: [usize; 25],
    cells: usize,
    pending_blocks: usize,
    capacity: usize,
    sink: F,
    failed: bool,
}

impl<F> VariantArrayCellWriter<F>
where
    F: FnMut(&mut [Vec<u8>], &[Vec<u8>]) -> io::Result<()>,
{
    pub fn new(schema: &ArraySchema, sink: F) -> io::Result<Self> {
        let expected = super::variant_array_schema::germline_array_schema(Path::new("/array"))?;
        if !schema.same_layout(&expected) {
            return Err(io::Error::new(
                ErrorKind::Unsupported,
                "Unsupported germline array layout",
            ));
        }
        let mut widths = [0; 25];
        let mut fixed = Vec::with_capacity(26);
        let capacity = schema.capacity();
        for (i, width) in widths.iter_mut().enumerate() {
            let size = schema.cell_size(i)?;
            if !schema.var_size(i) {
                *width = size;
            }
            fixed.push(Vec::with_capacity(size * capacity));
        }
        fixed.push(Vec::with_capacity(16 * capacity));
        Ok(Self {
            fixed,
            payloads: vec![Vec::new(); 25],
            offsets: [0; 25],
            widths,
            cells: 0,
            pending_blocks: 0,
            capacity,
            sink,
            failed: false,
        })
    }
    pub fn write_cell_sorted(
        &mut self,
        row: i64,
        col: i64,
        end: i64,
        cell: &EncodedCell,
    ) -> io::Result<()> {
        if self.failed {
            return Err(invalid("A prior cell write failed"));
        }
        self.failed = true;
        self.fixed[0].extend_from_slice(&end.to_le_bytes());
        match &cell.0 {
            CellData::Block(block) => self.write_reference_block(block),
            CellData::General(fields) => self.write_fields(fields)?,
            CellData::Empty => return Err(invalid("Missing cell payload")),
        }
        self.fixed[25].extend_from_slice(&row.to_le_bytes());
        self.fixed[25].extend_from_slice(&col.to_le_bytes());
        self.cells += 1;
        if self.cells == self.capacity {
            self.flush()?;
        }
        self.failed = false;
        Ok(())
    }

    /// The full schema comparison in new() guarantees this field order.
    /// Fixed nulls use TileDB max values, variable nulls advance no offsets.
    fn write_reference_block(&mut self, block: &ReferenceBlock) {
        self.pending_blocks += 1;
        self.payloads[1].push(block.reference);
        for value in &block.pl {
            self.payloads[22].extend_from_slice(value);
        }
        self.fixed[16].extend_from_slice(&block.dp);
        self.fixed[17].extend_from_slice(&block.gq);
        self.fixed[19].extend_from_slice(&block.min_dp);
    }

    // Consecutive blocks use the same missing values and regular offsets.
    // Flush the deferred columns before writing an irregular cell or ending
    // a tile, including a partial tile at the end of a fragment.
    fn flush_blocks(&mut self) -> io::Result<()> {
        let n = std::mem::take(&mut self.pending_blocks);
        if n == 0 {
            return Ok(());
        }
        fn repeat<const W: usize>(dest: &mut Vec<u8>, value: [u8; W], count: usize) {
            dest.reserve(count * W);
            // Eight values per copy, with no temporary heap allocation.
            let batch = [value; 8];
            for _ in 0..count / 8 {
                dest.extend_from_slice(batch.as_flattened());
            }
            dest.extend_from_slice(&batch.as_flattened()[..(count % 8) * W]);
        }
        let n64 = n as u64;
        for (i, delta) in [(1, 1u64), (2, 1), (18, 12), (22, 12)] {
            let base = self.offsets[i];
            self.offsets[i] = n64
                .checked_mul(delta)
                .and_then(|len| base.checked_add(len))
                .ok_or_else(|| invalid("Variable attribute offset overflow"))?;
            let buf = &mut self.fixed[i];
            buf.reserve(n * 8);
            for j in 0..n64 {
                buf.extend_from_slice(&(base + j * delta).to_le_bytes());
            }
        }
        for i in [3, 5, 10, 11, 15, 20, 21] {
            repeat(&mut self.fixed[i], self.offsets[i].to_le_bytes(), n);
        }
        const INT: [u8; 4] = i32::MAX.to_le_bytes();
        const FLOAT: [u8; 4] = f32::MAX.to_le_bytes();
        for i in [4, 7, 8, 9, 12, 14] {
            repeat(&mut self.fixed[i], FLOAT, n);
        }
        for (i, count) in [(6, n), (13, n * 2), (23, n), (24, n * 4)] {
            repeat(&mut self.fixed[i], INT, count);
        }
        let alt = &mut self.payloads[2];
        alt.resize(alt.len() + n, b'&');
        let gt = &mut self.payloads[18];
        gt.resize(gt.len() + 12 * n, 0);
        Ok(())
    }

    fn write_fields(&mut self, cell: &Fields) -> io::Result<()> {
        self.flush_blocks()?;
        for (i, field) in (1..25).zip(cell.fields()) {
            let dest = &mut self.fixed[i];
            if self.widths[i] == 0 {
                dest.extend_from_slice(&self.offsets[i].to_le_bytes());
                self.offsets[i] = self.offsets[i]
                    .checked_add(field.len() as u64)
                    .ok_or_else(|| invalid("Variable attribute offset overflow"))?;
                self.payloads[i].extend_from_slice(field);
            } else if self.widths[i] == field.len() {
                dest.extend_from_slice(field);
            } else {
                return Err(invalid("Incorrect fixed field size"));
            }
        }
        Ok(())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.flush_blocks()?;
        (self.sink)(&mut self.fixed, &self.payloads)?;
        for v in self.fixed.iter_mut().chain(&mut self.payloads) {
            v.clear();
        }
        self.cells = 0;
        Ok(())
    }
    pub fn finish(mut self) -> io::Result<()> {
        if self.failed {
            return Err(invalid("Cannot finish a failed cell writer"));
        }
        if self.cells > 0 {
            self.flush()?;
        }
        Ok(())
    }
}

// A projected template has schema-specific missing values and byte
// widths. Derive them from the first validated row, then append constant
// columns in runs. Coordinate and changing payload columns stay in order.
struct ProjectedRun {
    identity: std::sync::Arc<[usize; 5]>,
    varying: [(usize, bool); 5],
    fixed: Vec<(usize, Vec<u8>)>,
    payloads: Vec<(usize, Vec<u8>)>,
    strides: Vec<(usize, u64)>,
    count: usize,
}

impl ProjectedRun {
    fn new(
        widths: &[usize],
        cell: &crate::vcf::vcf2binary::ProjectedCell,
        identity: &std::sync::Arc<[usize; 5]>,
    ) -> io::Result<Self> {
        let mut run = Self {
            identity: identity.clone(),
            varying: identity.map(|i| (i, widths[i] == 0)),
            fixed: Vec::new(),
            payloads: Vec::new(),
            strides: Vec::new(),
            count: 0,
        };
        for (i, value) in (1..widths.len()).zip(cell.fields()) {
            let variable = widths[i] == 0;
            if variable {
                run.strides.push((i, value.len() as u64));
            } else if widths[i] != value.len() {
                return Err(invalid("Incorrect fixed field size"));
            }
            if !identity.contains(&i) && !value.is_empty() {
                let constant = if variable { &mut run.payloads } else { &mut run.fixed };
                constant.push((i, value.to_vec()));
            }
        }
        Ok(run)
    }
}

/// Attribute-major batch writer for a resolved VidMapper projection.
/// The original germline writer retains its specialized block fast path.
pub(crate) struct ProjectedCellWriter {
    fixed: Vec<Vec<u8>>,
    payloads: Vec<Vec<u8>>,
    widths: Vec<usize>,
    offsets: Vec<u64>,
    count: usize,
    capacity: usize,
    run: Option<ProjectedRun>,
}

impl ProjectedCellWriter {
    pub fn new(schema: &ArraySchema) -> io::Result<Self> {
        let n = schema.attributes().len();
        let mut widths = Vec::with_capacity(n);
        let mut fixed = Vec::with_capacity(n + 1);
        let capacity = schema.capacity();
        for i in 0..n {
            let size = schema.cell_size(i)?;
            widths.push(if schema.var_size(i) { 0 } else { size });
            fixed.push(Vec::with_capacity(
                size.checked_mul(capacity)
                    .ok_or_else(|| invalid("Tile length overflow"))?,
            ));
        }
        fixed.push(Vec::with_capacity(16 * capacity));
        Ok(Self {
            fixed,
            widths,
            payloads: vec![Vec::new(); n],
            offsets: vec![0; n],
            count: 0,
            capacity,
            run: None,
        })
    }
    fn flush_run(&mut self) -> io::Result<()> {
        let Some(run) = &mut self.run else { return Ok(()) };
        let count = std::mem::take(&mut run.count);
        if count == 0 {
            return Ok(());
        }
        fn copies(dst: &mut Vec<u8>, value: &[u8], count: usize) -> io::Result<()> {
            let total = value.len().checked_mul(count).ok_or_else(|| invalid("Tile length overflow"))?;
            dst.reserve(total);
            let start = dst.len();
            dst.extend_from_slice(value);
            let mut written = value.len();
            while written < total {
                let size = written.min(total - written);
                dst.extend_from_within(start..start + size);
                written += size;
            }
            Ok(())
        }
        for &(i, stride) in &run.strides {
            let base = self.offsets[i];
            if stride == 0 {
                copies(&mut self.fixed[i], &base.to_le_bytes(), count)?;
                continue;
            }
            self.offsets[i] = (count as u64)
                .checked_mul(stride)
                .and_then(|size| base.checked_add(size))
                .ok_or_else(|| invalid("Variable attribute offset overflow"))?;
            for k in 0..count as u64 {
                self.fixed[i].extend_from_slice(&(base + k * stride).to_le_bytes());
            }
        }
        for (i, bytes) in &run.fixed {
            copies(&mut self.fixed[*i], bytes, count)?;
        }
        for (i, bytes) in &run.payloads {
            copies(&mut self.payloads[*i], bytes, count)?;
        }
        Ok(())
    }

    pub fn write_cell_sorted(
        &mut self,
        row: i64,
        col: i64,
        end: i64,
        cell: &crate::vcf::vcf2binary::ProjectedCell,
        writer: &mut FragmentWriter<'_>,
    ) -> io::Result<()> {
        let fields = cell.fields();
        let n = self.widths.len();
        if fields.len() + 1 != n {
            return Err(invalid("Incorrect projected cell width"));
        }
        self.fixed[0].extend_from_slice(&end.to_le_bytes());
        if let Some(identity) = &cell.block_fields {
            if !self.run.as_ref().is_some_and(|r| std::sync::Arc::ptr_eq(&r.identity, identity)) {
                self.flush_run()?;
                self.run = Some(ProjectedRun::new(&self.widths, cell, identity)?);
            }
            let run = self.run.as_mut().expect("projected run was initialized");
            for &(i, variable) in &run.varying {
                let column = if variable { &mut self.payloads[i] } else { &mut self.fixed[i] };
                column.extend_from_slice(cell.field(i));
            }
            run.count += 1;
        } else {
            self.flush_run()?;
            for (i, value) in (1..n).zip(fields) {
                if self.widths[i] == 0 {
                    self.fixed[i].extend_from_slice(&self.offsets[i].to_le_bytes());
                    self.offsets[i] = self.offsets[i]
                        .checked_add(value.len() as u64)
                        .ok_or_else(|| invalid("Variable attribute offset overflow"))?;
                    self.payloads[i].extend_from_slice(value);
                } else if self.widths[i] == value.len() {
                    self.fixed[i].extend_from_slice(value);
                } else {
                    return Err(invalid("Incorrect fixed field size"));
                }
            }
        }
        self.fixed[n].extend_from_slice(&row.to_le_bytes());
        self.fixed[n].extend_from_slice(&col.to_le_bytes());
        self.count += 1;
        if self.count == self.capacity {
            self.flush(writer)?;
        }
        Ok(())
    }

    pub fn flush(&mut self, writer: &mut FragmentWriter<'_>) -> io::Result<()> {
        if self.count > 0 {
            self.flush_run()?;
            writer.write_tile(&mut self.fixed, &self.payloads)?;
            for bytes in self.fixed.iter_mut().chain(&mut self.payloads) {
                bytes.clear();
            }
            self.count = 0;
        }
        Ok(())
    }
}
