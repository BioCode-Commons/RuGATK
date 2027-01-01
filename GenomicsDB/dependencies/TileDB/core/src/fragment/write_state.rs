//! Sparse GenomicsDB fragment writes for TileDB 86e7245.
//! The fragment marker is created only after every field and index is closed.
use crate::array::array_schema::ArraySchema;
use crate::codec::codec_filter_delta_encode::CodecDeltaEncode;
use crate::codec::codec_gzip::{CodecGzip, Wrapper};
use crate::fragment::book_keeping::BookKeeping;
use std::fs::{self, File};
use std::io::{self, BufWriter, ErrorKind, Write};
use std::path::{Path, PathBuf};

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

#[cfg(feature = "fast-deflate")]
#[path = "sparse.rs"]
mod sparse;

struct Field {
    file: BufWriter<File>,
    pos: usize,
    filter: Option<CodecDeltaEncode>,
    level: i32,
    #[cfg(feature = "fast-deflate")]
    fast_level: Option<usize>,
    #[cfg(feature = "fast-deflate")]
    sparse_stride: usize,
    #[cfg(feature = "fast-deflate")]
    multi_row_coordinates: bool,
    // A repeated field tile can reuse its own last member. Keep at most
    // one highly compressible tile per field, after any delta transform.
    previous: Vec<u8>,
    previous_len: usize,
    member: Vec<u8>,
}

impl Field {
    // Offset streams can start with an absolute value, then repeat one
    // word. Check every byte of the suffix against the preceding word.
    fn repeated_tail(bytes: &[u8]) -> bool {
        bytes.len() >= 16 && bytes[16..] == bytes[8..bytes.len() - 8]
    }

    fn matches(&self, bytes: &[u8]) -> bool {
        !self.previous.is_empty()
            && self.previous_len == bytes.len()
            && bytes.starts_with(&self.previous)
            && (bytes.len() == self.previous.len() || Self::repeated_tail(bytes))
    }

    fn same_encoder(&self, other: &Field) -> bool {
        #[cfg(feature = "fast-deflate")]
        if self.fast_level != other.fast_level {
            return false;
        }
        self.level == other.level
    }

    fn create(path: PathBuf, filter: Option<CodecDeltaEncode>, level: i32) -> io::Result<Self> {
        let file = BufWriter::with_capacity(64 << 10, File::create_new(path)?);
        Ok(Self {
            file,
            pos: 0,
            filter,
            level,
            #[cfg(feature = "fast-deflate")]
            fast_level: None,
            #[cfg(feature = "fast-deflate")]
            sparse_stride: 0,
            #[cfg(feature = "fast-deflate")]
            multi_row_coordinates: false,
            previous: Vec::new(),
            previous_len: 0,
            member: Vec::new(),
        })
    }
}

#[derive(Default)]
struct Encoders {
    zlib: [Option<CodecGzip>; 11],
    #[cfg(feature = "fast-deflate")]
    fast: [Option<crate::codec::codec_deflate::Deflater>; 8],
    // The sparse writer appends and truncates, whereas the general codecs
    // write into an initialized slice. A failed sparse probe must not force
    // the dense encoder to reinitialize a full tile's worth of output.
    #[cfg(feature = "fast-deflate")]
    sparse: Vec<u8>,
}
impl Encoders {
    fn encode<'a>(
        &'a mut self,
        field: &Field,
        bytes: &[u8],
        buffer: &'a mut Vec<u8>,
    ) -> io::Result<&'a [u8]> {
        #[cfg(feature = "fast-deflate")]
        if let Some(level) = field.fast_level {
            if field.multi_row_coordinates {
                if let Some(size) = sparse::row_pairs(bytes, &mut self.sparse) {
                    return Ok(&self.sparse[..size]);
                }
            } else if field.sparse_stride != 0 {
                if let Some(size) = sparse::compress(bytes, &mut self.sparse, field.sparse_stride) {
                    return Ok(&self.sparse[..size]);
                }
            }
            let codec = &mut self.fast[level];
            if codec.is_none() {
                *codec = Some(crate::codec::codec_deflate::Deflater::new(level as i32)?);
            }
            let size = codec.as_mut().unwrap().encode(bytes, buffer)?;
            return Ok(&buffer[..size]);
        }
        let codec = &mut self.zlib[(field.level + 1) as usize];
        if codec.is_none() {
            *codec = Some(CodecGzip::new(Wrapper::Tile, field.level)?);
        }
        let size = codec.as_mut().unwrap().do_compress_tile(bytes, buffer)?;
        Ok(&buffer[..size])
    }
}

pub struct WriteState<'a> {
    dir: PathBuf,
    schema: &'a ArraySchema,
    book: BookKeeping,
    fixed: Vec<Field>,
    payloads: Vec<Option<Field>>,
    var_position: Vec<u64>,
    codecs: Encoders,
    buffer: Vec<u8>,
    failed: bool,
}

impl<'a> WriteState<'a> {
    pub fn create(dir: &Path, schema: &'a ArraySchema) -> io::Result<Self> {
        let n = schema.attributes().len();
        let book = BookKeeping::new(n, schema.capacity(), schema.domain())?;
        fs::create_dir(dir)?;
        let mut fixed = Vec::with_capacity(n + 1);
        let mut payloads = Vec::with_capacity(n);
        for (id, name) in schema.attributes().iter().enumerate() {
            let var = schema.var_size(id);
            let filter = var.then_some(CodecDeltaEncode::Offsets);
            fixed.push(Field::create(
                dir.join(format!("{name}.tdb")),
                filter,
                schema.compression_level(id, var)?,
            )?);
            payloads.push(if var {
                Some(Field::create(
                    dir.join(format!("{name}_var.tdb")),
                    None,
                    schema.compression_level(id, false)?,
                )?)
            } else {
                None
            });
        }
        fixed.push(Field::create(
            dir.join("__coords.tdb"),
            Some(CodecDeltaEncode::Coordinates),
            schema.compression_level(n, false)?,
        )?);
        Ok(Self {
            dir: dir.to_owned(),
            schema,
            book,
            fixed,
            payloads,
            var_position: vec![0; n],
            codecs: Encoders::default(),
            buffer: Vec::new(),
            failed: false,
        })
    }

    /// Select levels once per stream, before writing the first tile. Keep
    /// explicit zlib levels untouched. Coordinate and offset delta filters
    /// are unchanged. Dense likelihoods benefit from a deeper search.
    #[cfg(feature = "fast-deflate")]
    pub fn enable_fast_deflate(&mut self, rows: usize) -> io::Result<()> {
        if self.failed || self.book.tile_num() != 0 {
            return Err(invalid("Cannot change compression after writing"));
        }
        // Sparse fixed-width values and offset deltas often repeat at a
        // short stride. A failed compression attempt falls back to the
        // same general encoder as dense values, preserving the zlib format.
        for (id, name) in self.schema.attributes().iter().enumerate() {
            let fixed = &mut self.fixed[id];
            if fixed.level == -1 {
                if !matches!(name.as_str(), "END" | "DP_FORMAT" | "MIN_DP" | "GQ") {
                    fixed.sparse_stride = if self.schema.var_size(id) { 8 } else { 4 };
                }
                // Interleaved multi-value cells have comparatively few
                // single-stride copies in single-input fragments.
                if rows == 1 && name == "SB" {
                    fixed.sparse_stride = 0;
                }
                fixed.fast_level = Some(match name.as_str() {
                    "SB" if rows == 1 => 2,
                    "AD" | "MLEAC" | "MLEAF" | "PID" | "PGT" => 2,
                    _ => 1,
                });
            }
            if let Some(field) = self.payloads[id].as_mut() {
                if field.level == -1 {
                    if name == "GT" {
                        field.sparse_stride = 12;
                    }
                    field.fast_level = Some(match name.as_str() {
                        "GT" => 2,
                        "PL" if rows > 1 => 2,
                        _ => 1,
                    });
                }
            }
        }
        let coords = self.fixed.last_mut().unwrap();
        if coords.level == -1 {
            // A one-row fragment has a constant row coordinate. Use a
            // deeper search on its interleaved deltas, while keeping
            // the cheaper encoder for variable sample rows.
            if rows == 1 {
                coords.sparse_stride = 16;
            } else {
                coords.multi_row_coordinates = true;
            }
            coords.fast_level = Some(if rows == 1 { 3 } else { 1 });
        }
        Ok(())
    }

    /// Supply one tile in schema order. The last fixed buffer contains
    /// coordinates. Offset and coordinate buffers are consumed in place.
    /// A failed write permanently prevents publication of this fragment.
    pub fn write_tile(&mut self, fixed: &mut [Vec<u8>], payloads: &[Vec<u8>]) -> io::Result<()> {
        let n = self.schema.attributes().len();
        if self.failed || fixed.len() != n + 1 || payloads.len() != n {
            return Err(invalid("Invalid fragment state or tile field count"));
        }
        self.failed = true;
        let coords = &fixed[n];
        let cells = coords.len() / 16;
        if cells == 0
            || cells > self.schema.capacity()
            || coords.len() % 16 != 0
            || (self.book.tile_num() > 0 && self.book.last_tile_cell_num != self.schema.capacity())
        {
            return Err(invalid("Invalid sparse tile length"));
        }
        // A short first tile is the entire fragment. Use the original zlib
        // levels here: in small partitions the faster encoder can increase
        // the size of the many short attribute streams. Decide before any
        // field is written, so cached members never span an encoder change.
        #[cfg(feature = "fast-deflate")]
        if cells < self.schema.capacity() && self.book.tile_num() == 0 {
            for field in self.fixed.iter_mut().chain(self.payloads.iter_mut().flatten()) {
                field.fast_level = None;
            }
        }
        let mut rect = [i64::MAX, i64::MIN, i64::MAX, i64::MIN];
        let mut pair = [0i64; 4];
        let mut last = self.book.bounding_coords.last().map(|p| (p[3], p[2]));
        for (j, point) in coords.chunks_exact(16).enumerate() {
            let row = i64::from_le_bytes(point[..8].try_into().unwrap());
            let col = i64::from_le_bytes(point[8..].try_into().unwrap());
            if last.is_some_and(|v| v > (col, row)) {
                return Err(invalid("Unsorted sparse tile"));
            }
            last = Some((col, row));
            if j == 0 {
                pair[0] = row;
                pair[1] = col;
            }
            pair[2] = row;
            pair[3] = col;
            rect[0] = rect[0].min(row);
            rect[1] = rect[1].max(row);
            rect[2] = rect[2].min(col);
            rect[3] = rect[3].max(col);
        }
        let d = self.schema.domain();
        if rect[0] < d[0] || rect[1] > d[1] || rect[2] < d[2] || rect[3] > d[3] {
            return Err(invalid("Coordinates outside sparse domain"));
        }
        let mut adjacent: Option<&[u8]> = None;
        for (id, data) in fixed.iter_mut().enumerate() {
            let prior_bytes = adjacent.take();
            if self.schema.cell_size(id)?.checked_mul(cells) != Some(data.len()) {
                return Err(invalid("Incorrect fixed attribute length"));
            }
            if id < n {
                if let Some(field) = &mut self.payloads[id] {
                    let mut current = self.var_position[id];
                    let end = current
                        .checked_add(payloads[id].len() as u64)
                        .ok_or_else(|| invalid("Offset overflow"))?;
                    for (j, w) in data.chunks_exact(8).enumerate() {
                        let v = u64::from_le_bytes(w.try_into().unwrap());
                        if (j == 0 && v != current) || v < current || v > end {
                            return Err(invalid("Variable field offset outside tile"));
                        }
                        current = v;
                    }
                    self.var_position[id] = end;
                    self.book.tile_var_sizes[id].push(payloads[id].len());
                    self.book.tile_var_offsets[id].push(field.pos);
                    if !payloads[id].is_empty() {
                        compress_and_write_tile(
                            field,
                            &payloads[id],
                            &mut self.codecs,
                            &mut self.buffer,
                        )?;
                    }
                } else if !payloads[id].is_empty() {
                    return Err(invalid("Payload for fixed attribute"));
                }
            }
            let (prior, tail) = self.fixed.split_at_mut(id);
            let field = &mut tail[0];
            self.book.tile_offsets[id].push(field.pos);
            if let Some(filter) = field.filter {
                filter.code(data)?;
                // Adjacent Number=A attributes often have the same offsets.
                // Compare the entire transformed tile, including its first
                // absolute offset. The two output files keep independent cursors.
                if let Some(left) = prior.last() {
                    if field.same_encoder(left) && prior_bytes == Some(data.as_slice()) {
                        write_member(&mut field.file, &mut field.pos, &left.member)?;
                        continue;
                    }
                }
            }
            if compress_and_write_tile(field, data, &mut self.codecs, &mut self.buffer)? {
                adjacent = Some(data);
            }
        }
        self.book.mbrs.push(rect);
        self.book.bounding_coords.push(pair);
        self.book.last_tile_cell_num = cells;
        self.failed = false;
        Ok(())
    }

    pub fn finalize(mut self) -> io::Result<()> {
        if self.failed || self.book.tile_num() == 0 {
            return Err(invalid("Incomplete sparse fragment"));
        }
        for field in self
            .fixed
            .iter_mut()
            .chain(self.payloads.iter_mut().flatten())
        {
            field.file.flush()?;
        }
        drop(self.fixed);
        drop(self.payloads);
        drop(self.codecs);
        let bytes = self.book.flush()?;
        drop(self.book);
        let mut gzip = CodecGzip::new(Wrapper::BookKeeping, -1)?;
        let n = gzip.do_compress_tile(&bytes, &mut self.buffer)?;
        let mut index = File::create_new(self.dir.join("__book_keeping.tdb.gz"))?;
        index.write_all(&self.buffer[..n])?;
        index.flush()?;
        drop(index);
        File::create_new(self.dir.join("__tiledb_fragment.tdb"))?;
        Ok(())
    }
}

fn compress_and_write_tile(
    field: &mut Field,
    bytes: &[u8],
    codecs: &mut Encoders,
    buffer: &mut Vec<u8>,
) -> io::Result<bool> {
    // Return true only when field.member belongs to this tile. The next
    // column can then compare against the original transformed slice.
    if field.matches(bytes) {
        write_member(&mut field.file, &mut field.pos, &field.member)?;
        return Ok(true);
    }
    let encoded = codecs.encode(field, bytes, buffer)?;
    let size = encoded.len();
    write_member(&mut field.file, &mut field.pos, encoded)?;
    if size > 256 || !(256..=262144).contains(&bytes.len()) {
        return Ok(false);
    }
    field.member.clear();
    field.member.extend_from_slice(encoded);
    field.previous.clear();
    field.previous_len = bytes.len();
    if size <= 96 && bytes.len() <= 32768 {
        field.previous.extend_from_slice(bytes);
    } else if Field::repeated_tail(bytes) {
        field.previous.extend_from_slice(&bytes[..16]);
    } else {
        // Available to the adjacent column only. Never reuse a prefix
        // without checking the entire original input.
        field.previous_len = 0;
    }
    Ok(true)
}
fn write_member(file: &mut BufWriter<File>, pos: &mut usize, output: &[u8]) -> io::Result<()> {
    let size = output.len();
    file.write_all(output)?;
    *pos = pos
        .checked_add(size)
        .ok_or_else(|| invalid("Fragment size overflow"))?;
    Ok(())
}
