//! Rust counterpart of the local array access in variant_storage_manager.cc.
//! Only finalized, single-fragment arrays are supported here. A reader must
//! never silently ignore a second fragment from an incremental import.
use rugatk_tiledb::array::array_schema::ArraySchema;
use rugatk_tiledb::fragment::book_keeping::BookKeeping;
use rugatk_tiledb::fragment::read_state::{load_book_keeping, ReadState};
use rugatk_tiledb::fragment::write_state::WriteState;
use std::fs::{self, File};
use std::io::{self, ErrorKind, Read};
use std::path::{Path, PathBuf};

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
    schema: ArraySchema,
    book: BookKeeping,
    fragment: PathBuf,
    tile_limit: usize,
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
        let mut fragment = None;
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
            if fragment.replace(dir).is_some() {
                return Err(io::Error::new(
                    ErrorKind::Unsupported,
                    "Multiple GenomicsDB fragments",
                ));
            }
        }
        let fragment = fragment.ok_or_else(|| invalid("No finalized array fragment"))?;
        let bytes = read_metadata(&fragment.join("__book_keeping.tdb.gz"), self.metadata_limit)?;
        let book = load_book_keeping(&schema, &bytes, self.metadata_limit)?;
        Ok(VariantArray {
            schema,
            book,
            fragment,
            tile_limit: self.tile_limit,
        })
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
            CellData::Block(block) => self.write_reference_block(block)?,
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
    fn write_reference_block(&mut self, block: &ReferenceBlock) -> io::Result<()> {
        const INT: [u8; 4] = i32::MAX.to_le_bytes();
        const FLOAT: [u8; 4] = f32::MAX.to_le_bytes();
        for i in [1, 2, 3, 5, 10, 11, 15, 18, 20, 21, 22] {
            self.fixed[i].extend_from_slice(&self.offsets[i].to_le_bytes());
        }
        for (i, delta) in [(1, 1), (2, 1), (18, 12), (22, 12)] {
            self.offsets[i] = self.offsets[i]
                .checked_add(delta)
                .ok_or_else(|| invalid("Variable attribute offset overflow"))?;
        }
        self.payloads[1].push(block.reference);
        self.payloads[2].push(b'&');
        self.payloads[18].extend_from_slice(&[0; 12]); // GT 0/0
        for value in &block.pl {
            self.payloads[22].extend_from_slice(value);
        }
        for i in [4, 7, 8, 9, 12, 14] {
            self.fixed[i].extend_from_slice(&FLOAT);
        }
        self.fixed[6].extend_from_slice(&INT); // INFO DP
        self.fixed[13].extend_from_slice(&INT); // RAW_MQandDP
        self.fixed[13].extend_from_slice(&INT);
        self.fixed[16].extend_from_slice(&block.dp);
        self.fixed[17].extend_from_slice(&block.gq);
        self.fixed[19].extend_from_slice(&block.min_dp);
        self.fixed[23].extend_from_slice(&INT);
        for _ in 0..4 {
            self.fixed[24].extend_from_slice(&INT);
        }
        Ok(())
    }

    fn write_fields(&mut self, cell: &Fields) -> io::Result<()> {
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
