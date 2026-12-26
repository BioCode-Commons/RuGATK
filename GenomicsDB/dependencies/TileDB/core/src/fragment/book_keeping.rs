/*
 * The MIT License
 *
 * Copyright (c) 2016 MIT and Intel Corporation
 * Copyright (c) 2021-2022 Omics Data Automation Inc.
 * Copyright (c) 2024 dātma, inc™
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//! TileDB 86e7245, core/src/fragment/book_keeping.cc. The caller supplies
//! the decompressed local fragment and checks the schema: sparse, two i64
//! coordinates, little-endian 64-bit size_t and off_t, as used by GenomicsDB.

use std::io::{self, ErrorKind, Read};
use std::ops::Range;

#[derive(Debug)]
pub struct BookKeeping {
    /// [row min, row max, column min, column max], before domain expansion.
    pub non_empty_domain: Option<[i64; 4]>,
    /// One minimum bounding rectangle per tile, in domain order.
    pub mbrs: Vec<[i64; 4]>,
    /// First row, first column, last row, last column in storage order.
    pub bounding_coords: Vec<[i64; 4]>,
    /// File offsets of compressed tiles. Coordinates follow all attributes.
    /// Uncompressed attributes have no offsets in the bookkeeping file.
    pub tile_offsets: Vec<Vec<usize>>,
    /// Compressed variable payload offsets, excluding coordinates.
    pub tile_var_offsets: Vec<Vec<usize>>,
    /// Uncompressed variable payload sizes in bytes.
    pub tile_var_sizes: Vec<Vec<usize>>,
    pub last_tile_cell_num: usize,
    capacity: usize,
}

impl BookKeeping {
    /// Initialize an empty sparse fragment as in BookKeeping::init.
    pub fn new(attribute_num: usize, capacity: usize, domain: [i64; 4]) -> io::Result<Self> {
        if capacity == 0 || i64::try_from(capacity).is_err() {
            return Err(invalid("Invalid sparse tile capacity"));
        }
        validate_rectangle(&domain)?;
        let with_coords = attribute_num
            .checked_add(1)
            .ok_or_else(|| invalid("Bookkeeping attribute count overflow"))?;
        let empty_tables = |count: usize| -> io::Result<Vec<Vec<usize>>> {
            let mut tables = Vec::new();
            tables.try_reserve_exact(count).map_err(io::Error::other)?;
            tables.resize_with(count, Vec::new);
            Ok(tables)
        };
        Ok(Self {
            non_empty_domain: Some(domain),
            mbrs: Vec::new(),
            bounding_coords: Vec::new(),
            tile_offsets: empty_tables(with_coords)?,
            tile_var_offsets: empty_tables(attribute_num)?,
            tile_var_sizes: empty_tables(attribute_num)?,
            last_tile_cell_num: 0,
            capacity,
        })
    }

    /// `attribute_num` excludes the coordinate attribute. Both this count
    /// and the sparse tile capacity come from the array schema.
    pub fn load(mut bytes: &[u8], attribute_num: usize, capacity: usize) -> io::Result<Self> {
        if capacity == 0 || i64::try_from(capacity).is_err() {
            return Err(invalid("Invalid sparse tile capacity"));
        }
        let non_empty_domain = load_non_empty_domain(&mut bytes)?;
        let mbrs = load_mbrs(&mut bytes)?;
        let bounding_coords = load_bounding_coords(&mut bytes, &mbrs)?;
        // Three counts per attribute, a coordinate count and the final
        // cell count. Bound all schema-driven allocations by the actual input.
        let words = bytes.len() / 8;
        if words < 2 || attribute_num > (words - 2) / 3 {
            return Err(invalid("Missing tile offset or size tables"));
        }
        let tiles = mbrs.len();
        let tile_offsets = load_tile_offsets(&mut bytes, attribute_num, tiles)?;
        let tile_var_offsets = load_tile_var_offsets(&mut bytes, attribute_num, tiles)?;
        let tile_var_sizes = load_tile_var_sizes(&mut bytes, attribute_num, tiles)?;
        let last_tile_cell_num = load_last_tile_cell_num(&mut bytes, capacity)?;
        if !bytes.is_empty() {
            return Err(invalid("Unexpected trailing bytes in fragment bookkeeping"));
        }
        validate_variable_tiles(&tile_var_offsets, &tile_var_sizes)?;
        Ok(Self {
            non_empty_domain,
            mbrs,
            bounding_coords,
            tile_offsets,
            tile_var_offsets,
            tile_var_sizes,
            last_tile_cell_num,
            capacity,
        })
    }

    /// Write the uncompressed stream in BookKeeping::finalize order.
    /// The schema and gzip framing are external to this byte sequence.
    pub fn flush(&self) -> io::Result<Vec<u8>> {
        let tiles = self.tile_num();
        if self.bounding_coords.len() != tiles {
            return Err(invalid(
                "Bounding coordinate count differs from sparse tile count",
            ));
        }
        if self.tile_offsets.len().checked_sub(1) != Some(self.tile_var_offsets.len()) {
            return Err(invalid("Inconsistent bookkeeping attribute counts"));
        }
        validate_variable_tiles(&self.tile_var_offsets, &self.tile_var_sizes)?;
        // flush_last_tile_cell_num substitutes capacity for a full final tile.
        let last = if self.last_tile_cell_num == 0 {
            self.capacity
        } else {
            self.last_tile_cell_num
        };
        if last == 0 || last > self.capacity {
            return Err(invalid("Invalid last sparse tile cell count"));
        }

        // Four scalar words: domain size, two rectangle counts and last
        // tile cell count. Each attribute table also carries its own count.
        let tables = [
            &self.tile_offsets,
            &self.tile_var_offsets,
            &self.tile_var_sizes,
        ];
        let overflow = || invalid("Fragment bookkeeping size overflow");
        let mut words = tiles
            .checked_mul(8)
            .and_then(|n| {
                n.checked_add(if self.non_empty_domain.is_some() {
                    8
                } else {
                    4
                })
            })
            .ok_or_else(overflow)?;
        for table in tables {
            words = words.checked_add(table.len()).ok_or_else(overflow)?;
            for values in table {
                if !values.is_empty() && values.len() != tiles {
                    return Err(invalid("Unexpected number of entries in sparse tile table"));
                }
                words = words.checked_add(values.len()).ok_or_else(overflow)?;
            }
        }
        let mut bytes = Vec::new();
        bytes
            .try_reserve_exact(words.checked_mul(8).ok_or_else(overflow)?)
            .map_err(io::Error::other)?;
        if let Some(domain) = self.non_empty_domain {
            validate_rectangle(&domain)?;
            flush_length(&mut bytes, 32)?;
            flush_coords(&mut bytes, &domain);
        } else {
            flush_length(&mut bytes, 0)?;
        }
        flush_length(&mut bytes, tiles)?;
        for mbr in &self.mbrs {
            validate_rectangle(mbr)?;
            flush_coords(&mut bytes, mbr);
        }
        flush_length(&mut bytes, tiles)?;
        for (bounds, mbr) in self.bounding_coords.iter().zip(&self.mbrs) {
            validate_bounds(bounds, mbr)?;
            flush_coords(&mut bytes, bounds);
        }
        for (table, offsets) in tables.iter().copied().zip([true, true, false]) {
            for values in table {
                flush_length(&mut bytes, values.len())?;
                if offsets
                    && (values.first().is_some_and(|&v| v != 0)
                        || values.windows(2).any(|pair| pair[0] > pair[1]))
                {
                    return Err(invalid("Invalid first or decreasing tile offset"));
                }
                for &value in values {
                    flush_length(&mut bytes, value)?;
                }
            }
        }
        flush_length(&mut bytes, last)?;
        Ok(bytes)
    }

    pub fn tile_num(&self) -> usize {
        self.mbrs.len()
    }

    pub fn cell_num(&self, tile_pos: usize) -> io::Result<usize> {
        let tiles = self.tile_num();
        if tile_pos >= tiles {
            return Err(invalid("Invalid sparse tile index"));
        }
        Ok(if tile_pos == tiles - 1 {
            self.last_tile_cell_num
        } else {
            self.capacity
        })
    }

    /// Range of a compressed fixed-width tile or a variable field's
    /// compressed cell offsets. For the final tile use the actual file size.
    pub fn tile_range(
        &self,
        attribute_id: usize,
        tile_pos: usize,
        file_size: usize,
    ) -> io::Result<Range<usize>> {
        compressed_range(&self.tile_offsets, attribute_id, tile_pos, file_size, false)
    }

    /// Range in the separate variable payload file, which may be empty.
    pub fn tile_var_range(
        &self,
        attribute_id: usize,
        tile_pos: usize,
        file_size: usize,
    ) -> io::Result<Range<usize>> {
        let size = self
            .tile_var_sizes
            .get(attribute_id)
            .and_then(|sizes| sizes.get(tile_pos))
            .ok_or_else(|| invalid("Missing variable tile size"))?;
        compressed_range(
            &self.tile_var_offsets,
            attribute_id,
            tile_pos,
            file_size,
            *size == 0,
        )
    }
}

fn compressed_range(
    tables: &[Vec<usize>],
    attribute_id: usize,
    tile_pos: usize,
    file_size: usize,
    empty: bool,
) -> io::Result<Range<usize>> {
    let offsets = tables
        .get(attribute_id)
        .ok_or_else(|| invalid("Invalid attribute index"))?;
    let &start = offsets
        .get(tile_pos)
        .ok_or_else(|| invalid("Missing compressed tile offset"))?;
    let end = offsets.get(tile_pos + 1).copied().unwrap_or(file_size);
    if start > end || end > file_size || (start == end) != empty {
        return Err(invalid("Invalid compressed tile extent"));
    }
    Ok(start..end)
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn flush_length(bytes: &mut Vec<u8>, value: usize) -> io::Result<()> {
    let value =
        i64::try_from(value).map_err(|_| invalid("Oversized bookkeeping length or offset"))?;
    bytes.extend_from_slice(&value.to_le_bytes());
    Ok(())
}

fn flush_coords(bytes: &mut Vec<u8>, coords: &[i64; 4]) {
    for value in coords {
        bytes.extend_from_slice(&value.to_le_bytes());
    }
}

fn validate_variable_tiles(offsets: &[Vec<usize>], sizes: &[Vec<usize>]) -> io::Result<()> {
    if offsets.len() != sizes.len() {
        return Err(invalid("Inconsistent variable attribute counts"));
    }
    for (offsets, sizes) in offsets.iter().zip(sizes) {
        if offsets.len() != sizes.len() {
            return Err(invalid("Inconsistent variable tile counts"));
        }
        // WriteState::compress_and_write_tile_var records an empty
        // payload without advancing the current file offset.
        for (pair, &size) in offsets.windows(2).zip(sizes) {
            if (pair[0] == pair[1]) != (size == 0) {
                return Err(invalid("Inconsistent empty variable tile"));
            }
        }
    }
    Ok(())
}

fn word(bytes: &mut &[u8]) -> io::Result<i64> {
    let mut raw = [0u8; 8];
    bytes.read_exact(&mut raw)?;
    Ok(i64::from_le_bytes(raw))
}

// Counts and offsets are signed on disk. A size_t with its high bit set
// cannot describe a Rust byte slice either.
fn length(bytes: &mut &[u8]) -> io::Result<usize> {
    let value = word(bytes)?;
    isize::try_from(value)
        .ok()
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| invalid("Negative or oversized bookkeeping length or offset"))
}

fn reserve<T>(count: usize, available: usize, width: usize) -> io::Result<Vec<T>> {
    if count > available / width {
        return Err(invalid("Truncated fragment bookkeeping table"));
    }
    let mut items = Vec::new();
    items.try_reserve_exact(count).map_err(io::Error::other)?;
    Ok(items)
}

fn rectangle(bytes: &mut &[u8]) -> io::Result<[i64; 4]> {
    let rect = [word(bytes)?, word(bytes)?, word(bytes)?, word(bytes)?];
    validate_rectangle(&rect)?;
    Ok(rect)
}

fn validate_rectangle(rect: &[i64; 4]) -> io::Result<()> {
    if rect[0] > rect[1] || rect[2] > rect[3] {
        return Err(invalid(
            "Inverted sparse domain or minimum bounding rectangle",
        ));
    }
    Ok(())
}

fn load_non_empty_domain(bytes: &mut &[u8]) -> io::Result<Option<[i64; 4]>> {
    match length(bytes)? {
        0 => Ok(None),
        32 => rectangle(bytes).map(Some),
        _ => Err(invalid("Expected a two-dimensional int64 domain")),
    }
}

fn load_mbrs(bytes: &mut &[u8]) -> io::Result<Vec<[i64; 4]>> {
    let count = length(bytes)?;
    let mut mbrs = reserve(count, bytes.len(), 32)?;
    for _ in 0..count {
        mbrs.push(rectangle(bytes)?);
    }
    Ok(mbrs)
}

fn load_bounding_coords(bytes: &mut &[u8], mbrs: &[[i64; 4]]) -> io::Result<Vec<[i64; 4]>> {
    let count = length(bytes)?;
    if count != mbrs.len() {
        return Err(invalid(
            "Bounding coordinate count differs from sparse tile count",
        ));
    }
    let mut bounds = reserve(count, bytes.len(), 32)?;
    for mbr in mbrs {
        let pair = [word(bytes)?, word(bytes)?, word(bytes)?, word(bytes)?];
        validate_bounds(&pair, mbr)?;
        bounds.push(pair);
    }
    Ok(bounds)
}

fn validate_bounds(pair: &[i64; 4], &[r0, r1, c0, c1]: &[i64; 4]) -> io::Result<()> {
    for coord in pair.chunks_exact(2) {
        if !(r0..=r1).contains(&coord[0]) || !(c0..=c1).contains(&coord[1]) {
            return Err(invalid("Bounding coordinate outside tile rectangle"));
        }
    }
    Ok(())
}

fn load_tables(
    bytes: &mut &[u8],
    fields: usize,
    tiles: usize,
    offsets: bool,
) -> io::Result<Vec<Vec<usize>>> {
    let mut tables = reserve(fields, bytes.len(), 8)?;
    for _ in 0..fields {
        let count = length(bytes)?;
        if count != 0 && count != tiles {
            return Err(invalid("Unexpected number of entries in sparse tile table"));
        }
        let mut values = reserve(count, bytes.len(), 8)?;
        for _ in 0..count {
            let value = length(bytes)?;
            if offsets && values.last().map_or(value != 0, |&prev| value < prev) {
                return Err(invalid("Invalid first or decreasing tile offset"));
            }
            values.push(value);
        }
        tables.push(values);
    }
    Ok(tables)
}

fn load_tile_offsets(bytes: &mut &[u8], attrs: usize, tiles: usize) -> io::Result<Vec<Vec<usize>>> {
    load_tables(bytes, attrs + 1, tiles, true)
}

fn load_tile_var_offsets(
    bytes: &mut &[u8],
    attrs: usize,
    tiles: usize,
) -> io::Result<Vec<Vec<usize>>> {
    load_tables(bytes, attrs, tiles, true)
}

fn load_tile_var_sizes(
    bytes: &mut &[u8],
    attrs: usize,
    tiles: usize,
) -> io::Result<Vec<Vec<usize>>> {
    load_tables(bytes, attrs, tiles, false)
}

fn load_last_tile_cell_num(bytes: &mut &[u8], capacity: usize) -> io::Result<usize> {
    // flush_last_tile_cell_num writes capacity when the final tile is full.
    let cells = length(bytes)?;
    if cells == 0 || cells > capacity {
        return Err(invalid("Invalid last sparse tile cell count"));
    }
    Ok(cells)
}
