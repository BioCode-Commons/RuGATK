/*
 * The MIT License
 *
 * Copyright (c) 2016 MIT and Intel Corporation
 * Copyright (c) 2019-2020, 2022 Omics Data Automation, Inc.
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

//! TileDB 86e7245 ArraySchema. Local GenomicsDB v2 sparse arrays only.
//! Paths embedded by the writer are metadata, never used to open files.
use std::collections::HashSet;
use std::io::{self, ErrorKind, Read};
use std::path::Path;
use std::sync::Arc;

const VERSION: u32 = u32::MAX - 2;
const VAR_NUM: i32 = i32::MAX;
const INT64: u8 = 1;
const GZIP: u8 = 1;
const DELTA_GZIP: u8 = 0x11;
const MAX_NAME: usize = 255;
const TILEDB_NAME_MAX_LEN: usize = 4096;

/// Physical attribute types in the pinned TileDB C API.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum FieldType {
    Int32 = 0,
    Int64 = INT64,
    Float32 = 2,
    Float64 = 3,
    Char = 4,
}

#[derive(Debug)]
pub struct ArraySchema {
    array_workspace: Vec<u8>,
    array_name: Vec<u8>,
    capacity: usize,
    domain: [i64; 4],
    fields: Arc<FieldLayout>,
}

#[derive(Debug)]
struct FieldLayout {
    attributes: Vec<String>,
    types: Vec<u8>,
    cell_val_num: Vec<i32>,
    compression_level: Vec<u8>,
    offsets_compression_level: Vec<u8>,
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn take<'a>(bytes: &mut &'a [u8], size: usize) -> io::Result<&'a [u8]> {
    let (value, rest) = bytes
        .split_at_checked(size)
        .ok_or_else(|| invalid("Truncated array schema"))?;
    *bytes = rest;
    Ok(value)
}

fn int(bytes: &mut &[u8]) -> io::Result<i32> {
    let mut v = [0; 4];
    bytes.read_exact(&mut v)?;
    Ok(i32::from_le_bytes(v))
}

fn long(bytes: &mut &[u8]) -> io::Result<i64> {
    let mut v = [0; 8];
    bytes.read_exact(&mut v)?;
    Ok(i64::from_le_bytes(v))
}

fn string<'a>(bytes: &mut &'a [u8]) -> io::Result<&'a [u8]> {
    let size =
        usize::try_from(int(bytes)?).map_err(|_| invalid("Negative schema string length"))?;
    take(bytes, size)
}

fn put_string(out: &mut Vec<u8>, bytes: &[u8]) {
    // The constructor only accepts nonnegative i32 lengths.
    out.extend_from_slice(&(bytes.len() as i32).to_le_bytes());
    out.extend_from_slice(bytes);
}

fn register_attribute<'a>(names: &mut HashSet<&'a str>, name: &'a str) -> io::Result<()> {
    if name.is_empty()
        || name.len() > MAX_NAME
        || name.starts_with("__")
        || matches!(name, "." | ".." | "samples" | "position")
        || name.contains(['/', '\0', '\\'])
        || !names.insert(name)
    {
        return Err(invalid("Invalid or duplicate attribute name"));
    }
    Ok(())
}

fn validate_length(names: &HashSet<&str>, name: &str, n: i32) -> io::Result<()> {
    if n < 1 || (n == VAR_NUM && names.contains(format!("{name}_var").as_str())) {
        return Err(invalid(
            "Invalid cell length or variable field file collision",
        ));
    }
    Ok(())
}

impl ArraySchema {
    fn local_name(array_path: &Path) -> io::Result<&[u8]> {
        let path = array_path.as_os_str().as_encoded_bytes();
        if !array_path.is_absolute()
            || array_path.file_name().is_none()
            || path.len() > TILEDB_NAME_MAX_LEN
            || path.contains(&0)
        {
            return Err(invalid("Invalid local array path"));
        }
        Ok(path)
    }

    /// Create a partition of the same import. Physical attributes and
    /// codec levels are immutable. The array name is always the new path,
    /// with the same spelling and validation as in ArraySchema::new.
    pub fn at_path(&self, array_path: &Path) -> io::Result<Self> {
        Ok(Self {
            array_workspace: Vec::new(),
            array_name: Self::local_name(array_path)?.to_vec(),
            capacity: self.capacity,
            domain: self.domain,
            fields: Arc::clone(&self.fields),
        })
    }

    /// Initialize a local sparse array with default gzip compression and
    /// delta coding of coordinates and variable-width offsets. The caller
    /// supplies physical attributes in storage order, excluding coordinates.
    pub fn new(
        array_path: &Path,
        capacity: usize,
        domain: [i64; 4],
        fields: Vec<(String, FieldType, Option<usize>)>,
    ) -> io::Result<Self> {
        let path = Self::local_name(array_path)?;
        let count = fields.len();
        if capacity == 0
            || capacity > isize::MAX as usize / 16
            || count == 0
            || count >= i32::MAX as usize
        {
            return Err(invalid("Invalid tile capacity or attribute count"));
        }
        if domain[0] > domain[1] || domain[2] > domain[3] {
            return Err(invalid("Invalid sparse domain"));
        }
        let mut names = HashSet::new();
        for (name, _, _) in &fields {
            register_attribute(&mut names, name)?;
        }
        let mut cell_val_num = Vec::with_capacity(count);
        for (name, _, length) in &fields {
            let n = match *length {
                None => VAR_NUM,
                Some(n) if n < VAR_NUM as usize => n as i32,
                Some(_) => return Err(invalid("Invalid fixed cell length")),
            };
            validate_length(&names, name, n)?;
            cell_val_num.push(n);
        }
        let mut types = Vec::with_capacity(count + 1);
        let mut attributes = Vec::with_capacity(count);
        for (name, data_type, _) in fields {
            attributes.push(name);
            types.push(data_type as u8);
        }
        types.push(INT64);
        // Z_DEFAULT_COMPRESSION is -1, serialized as one byte.
        let level = (-1i8) as u8;
        let offsets_compression_level = cell_val_num
            .iter()
            .map(|&n| if n == VAR_NUM { level } else { 0 })
            .collect();
        Ok(Self {
            // ArraySchema::init leaves workspace unset and copies the path
            // supplied to tiledb_array_set_schema without canonicalizing it.
            array_workspace: Vec::new(),
            array_name: path.to_vec(),
            capacity,
            domain,
            fields: Arc::new(FieldLayout {
                attributes,
                types,
                cell_val_num,
                compression_level: vec![level; count + 1],
                offsets_compression_level,
            }),
        })
    }

    pub fn deserialize(mut bytes: &[u8]) -> io::Result<Self> {
        if int(&mut bytes)? as u32 != VERSION {
            return Err(invalid("Unsupported TileDB array schema version"));
        }
        let array_workspace = string(&mut bytes)?.to_vec();
        let array_name = string(&mut bytes)?.to_vec();
        if array_name.is_empty() || array_name.contains(&0) || array_workspace.contains(&0) {
            return Err(invalid("Invalid array path metadata"));
        }
        // Sparse, row-major tile order, column-major cell order.
        if take(&mut bytes, 3)? != [0, 0, 1] {
            return Err(invalid("Unsupported array layout"));
        }
        let capacity =
            usize::try_from(long(&mut bytes)?).map_err(|_| invalid("Invalid capacity"))?;
        let count =
            usize::try_from(int(&mut bytes)?).map_err(|_| invalid("Invalid attribute count"))?;
        if capacity == 0
            || capacity > isize::MAX as usize / 16
            || count == 0
            || count > bytes.len() / 14
        {
            return Err(invalid("Invalid tile capacity or attribute count"));
        }
        let mut attributes = Vec::new();
        let mut names = HashSet::new();
        for _ in 0..count {
            let name = std::str::from_utf8(string(&mut bytes)?)
                .map_err(|_| invalid("Invalid UTF-8 attribute name"))?;
            register_attribute(&mut names, name)?;
            attributes.push(name.to_owned());
        }
        if int(&mut bytes)? != 2
            || string(&mut bytes)? != b"samples"
            || string(&mut bytes)? != b"position"
            || int(&mut bytes)? != 32
        {
            return Err(invalid("Expected samples and position dimensions"));
        }
        let domain = [
            long(&mut bytes)?,
            long(&mut bytes)?,
            long(&mut bytes)?,
            long(&mut bytes)?,
        ];
        if domain[0] > domain[1] || domain[2] > domain[3] || int(&mut bytes)? != 0 {
            return Err(invalid("Invalid sparse domain or unexpected tile extents"));
        }
        let types = take(&mut bytes, count + 1)?.to_vec();
        if types[count] != INT64 || types.iter().any(|&t| t > 4) {
            return Err(invalid("Unsupported attribute or coordinate type"));
        }
        let mut cell_val_num = Vec::with_capacity(count);
        for name in &attributes {
            let n = int(&mut bytes)?;
            validate_length(&names, name, n)?;
            cell_val_num.push(n);
        }
        let codecs = take(&mut bytes, count + 1)?;
        let compression_level = take(&mut bytes, count + 1)?.to_vec();
        let offsets = take(&mut bytes, count)?;
        let offsets_compression_level = take(&mut bytes, count)?.to_vec();
        if !bytes.is_empty()
            || codecs[count] != DELTA_GZIP
            || codecs[..count].iter().any(|&v| v != GZIP)
            || compression_level.iter().any(|&v| !matches!(v, 0..=9 | 255))
        {
            return Err(invalid("Unsupported TileDB codec or trailing schema data"));
        }
        for i in 0..count {
            let valid = if cell_val_num[i] == VAR_NUM {
                offsets[i] == DELTA_GZIP && matches!(offsets_compression_level[i], 0..=9 | 255)
            } else {
                offsets[i] == 0 && offsets_compression_level[i] == 0
            };
            if !valid {
                return Err(invalid("Unexpected offset compression"));
            }
        }
        Ok(Self {
            array_workspace,
            array_name,
            capacity,
            domain,
            fields: Arc::new(FieldLayout {
                attributes,
                types,
                cell_val_num,
                compression_level,
                offsets_compression_level,
            }),
        })
    }

    pub fn serialize(&self) -> Vec<u8> {
        let count = self.fields.attributes.len();
        let mut out = VERSION.to_le_bytes().to_vec();
        put_string(&mut out, &self.array_workspace);
        put_string(&mut out, &self.array_name);
        out.extend_from_slice(&[0, 0, 1]);
        out.extend_from_slice(&(self.capacity as i64).to_le_bytes());
        out.extend_from_slice(&(count as i32).to_le_bytes());
        for name in &self.fields.attributes {
            put_string(&mut out, name.as_bytes());
        }
        out.extend_from_slice(&2i32.to_le_bytes());
        put_string(&mut out, b"samples");
        put_string(&mut out, b"position");
        out.extend_from_slice(&32i32.to_le_bytes());
        for v in self.domain {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out.extend_from_slice(&0i32.to_le_bytes());
        out.extend_from_slice(&self.fields.types);
        for v in &self.fields.cell_val_num {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out.resize(out.len() + count, GZIP);
        out.push(DELTA_GZIP);
        out.extend_from_slice(&self.fields.compression_level);
        out.extend(
            self.fields.cell_val_num
                .iter()
                .map(|&n| if n == VAR_NUM { DELTA_GZIP } else { 0 }),
        );
        out.extend_from_slice(&self.fields.offsets_compression_level);
        out
    }

    /// Compare the cell layout independently of array location and compression.
    pub fn same_layout(&self, other: &Self) -> bool {
        self.fields.attributes == other.fields.attributes
            && self.fields.types == other.fields.types
            && self.fields.cell_val_num == other.fields.cell_val_num
            && self.capacity == other.capacity
            && self.domain == other.domain
    }

    pub fn capacity(&self) -> usize {
        self.capacity
    }
    pub fn attributes(&self) -> &[String] {
        &self.fields.attributes
    }
    pub fn domain(&self) -> [i64; 4] {
        self.domain
    }
    pub fn var_size(&self, id: usize) -> bool {
        self.fields.cell_val_num.get(id) == Some(&VAR_NUM)
    }

    /// Fixed file width per cell. Variable attributes store one u64 offset.
    pub fn cell_size(&self, id: usize) -> io::Result<usize> {
        if id == self.fields.attributes.len() {
            return Ok(16);
        }
        if self.var_size(id) {
            return Ok(8);
        }
        let width: usize = match self.fields.types.get(id) {
            Some(0 | 2) => 4,
            Some(1 | 3) => 8,
            Some(4) => 1,
            _ => return Err(invalid("Unknown attribute")),
        };
        width
            .checked_mul(self.fields.cell_val_num[id] as usize)
            .ok_or_else(|| invalid("Cell too large"))
    }

    pub fn compression_level(&self, id: usize, offsets: bool) -> io::Result<i32> {
        let levels = if offsets {
            if !self.var_size(id) {
                return Err(invalid("No offsets for fixed field"));
            }
            &self.fields.offsets_compression_level
        } else {
            &self.fields.compression_level
        };
        levels
            .get(id)
            .map(|&v| v as i8 as i32)
            .ok_or_else(|| invalid("Unknown attribute"))
    }
}
