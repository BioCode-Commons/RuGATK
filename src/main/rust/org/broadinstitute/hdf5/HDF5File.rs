//! Local HDF5 subset used by org.broadinstitute.hdf5.HDF5File for count tables and panels.
//! Superblock v0, symbol-table groups, v1 object headers, and contiguous datasets.
//! This module owns representation only. Dataset names and coordinate rules live in
//! HDF5SimpleCountCollection and HDF5Utils.
#![allow(non_snake_case)]
use std::{
    collections::BTreeMap,
    fs,
    io::{self, Error, ErrorKind},
    path::Path,
};

const MAGIC: &[u8; 8] = b"\x89HDF\r\n\x1a\n";
// Version 1 variable-length ASCII string over unsigned bytes and IEEE F64LE.
const STRING: [u8; 24] = [
    0x19, 1, 0, 0, 16, 0, 0, 0, 0x10, 0, 0, 0, 1, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0,
];
const DOUBLE: [u8; 24] = [
    0x11, 0x20, 0x3f, 0, 8, 0, 0, 0, 0, 0, 64, 0, 52, 11, 0, 52, 255, 3, 0, 0, 0, 0, 0, 0,
];

fn invalid() -> Error {
    Error::new(
        ErrorKind::InvalidData,
        "Unsupported or invalid HDF5 count dataset",
    )
}
fn check(ok: bool) -> io::Result<()> {
    if ok {
        Ok(())
    } else {
        Err(invalid())
    }
}
fn align(n: usize) -> usize {
    (n + 7) & !7
}
fn put16(b: &mut [u8], p: usize, n: u16) {
    b[p..p + 2].copy_from_slice(&n.to_le_bytes())
}
fn put32(b: &mut [u8], p: usize, n: u32) {
    b[p..p + 4].copy_from_slice(&n.to_le_bytes())
}
fn put64(b: &mut [u8], p: usize, n: usize) {
    b[p..p + 8].copy_from_slice(&(n as u64).to_le_bytes())
}
fn alloc(v: &mut Vec<u8>, n: usize) -> usize {
    let start = v.len();
    v.resize(start + align(n), 0);
    start
}
fn message(v: &mut Vec<u8>, kind: u16, constant: bool, payload: &[u8]) {
    let p = alloc(v, 8 + payload.len());
    put16(v, p, kind);
    put16(v, p + 2, align(payload.len()) as u16);
    v[p + 4] = u8::from(constant);
    v[p + 8..p + 8 + payload.len()].copy_from_slice(payload);
}

#[derive(Clone, Copy)]
struct Object {
    address: usize,
    group: Option<(usize, usize)>,
}
impl Object {
    fn symbol(self, v: &mut [u8], p: usize, offset: usize) {
        put64(v, p, offset);
        put64(v, p + 8, self.address);
        if let Some((tree, heap)) = self.group {
            put32(v, p + 16, 1);
            put64(v, p + 24, tree);
            put64(v, p + 32, heap);
        }
    }
}

// Twice the symbol leaf and internal K values in the v0 superblock.
const SYMBOL_LINKS: usize = 8;
const TREE_CHILDREN: usize = 32;
const TREE_BYTES: usize = 24 + (TREE_CHILDREN + 1) * 8 + TREE_CHILDREN * 8;

// A level-zero TREE points to symbol nodes. Higher levels use the same
// (address, inclusive upper name) pairs to index the next level down.
// Keep the root in its original slot, even if another level is needed.
fn symbol_tree(
    v: &mut Vec<u8>,
    root: usize,
    mut children: usize,
    mut write_leaf: impl FnMut(&mut Vec<u8>, usize) -> (usize, usize),
) {
    let mut level = 0u8;
    let mut lower = Vec::<(usize, usize)>::new();
    loop {
        let nodes = children.div_ceil(TREE_CHILDREN);
        let mut parents = if nodes > 1 {
            Vec::with_capacity(nodes)
        } else {
            Vec::new()
        };
        let mut previous = None;
        let mut boundary = 0;
        let mut child = 0;
        for index in 0..nodes {
            let tree = if nodes == 1 {
                root
            } else {
                alloc(v, TREE_BYTES)
            };
            let n = children / nodes + usize::from(index < children % nodes);
            v[tree..tree + 4].copy_from_slice(b"TREE");
            v[tree + 5] = level;
            put16(v, tree + 6, n as u16);
            v[tree + 8..tree + 24].fill(255);
            if let Some(left) = previous {
                put64(v, tree + 8, left);
                put64(v, left + 16, tree);
            }
            // The exclusive low key is the previous sibling's high key,
            // or the empty heap string for the leftmost node.
            put64(v, tree + 24, boundary);
            for i in 0..n {
                let (address, high) = if level == 0 {
                    write_leaf(v, child)
                } else {
                    lower[child]
                };
                put64(v, tree + 32 + i * 16, address);
                put64(v, tree + 40 + i * 16, high);
                boundary = high;
                child += 1;
            }
            if nodes == 1 {
                return;
            }
            previous = Some(tree);
            parents.push((tree, boundary));
        }
        children = nodes;
        lower = parents;
        level += 1;
    }
}

pub(crate) struct Writer {
    bytes: Vec<u8>,
    groups: BTreeMap<String, BTreeMap<String, Object>>,
    // Reuse the last global heap until its free area or its 16-bit index runs out.
    heap: usize,
    next: usize,
    remaining: usize,
    index: u16,
}
impl Writer {
    pub(crate) fn new() -> Self {
        Self {
            bytes: vec![0; 96],
            groups: BTreeMap::new(),
            heap: 0,
            next: 0,
            remaining: 0,
            index: 0,
        }
    }
    fn group(&mut self, entries: BTreeMap<String, Object>) -> io::Result<Object> {
        // Balance entries across symbol nodes so non-root leaves have at least K links.
        let count = entries.len();
        check(count != 0)?;
        let leaves = count.div_ceil(SYMBOL_LINKS);
        let v = &mut self.bytes;
        let address = alloc(v, 40);
        let tree = alloc(v, TREE_BYTES);
        let heap = alloc(v, 32);
        let names = 8 + entries.keys().map(|s| align(1 + s.len())).sum::<usize>();
        let data = alloc(v, names + 16);
        v[address] = 1;
        put16(v, address + 2, 1);
        put32(v, address + 4, 1);
        put32(v, address + 8, 24);
        put16(v, address + 16, 17);
        put16(v, address + 18, 16);
        put64(v, address + 24, tree);
        put64(v, address + 32, heap);
        v[heap..heap + 4].copy_from_slice(b"HEAP");
        put64(v, heap + 8, names + 16);
        put64(v, heap + 16, names);
        put64(v, heap + 24, data);
        put64(v, data + names, 1);
        put64(v, data + names + 8, 16);
        let mut offset = 8;
        let mut items = entries.into_iter();
        symbol_tree(v, tree, leaves, |v, leaf| {
            let n = count / leaves + usize::from(leaf < count % leaves);
            let node = alloc(v, 8 + SYMBOL_LINKS * 40);
            let mut high = offset;
            v[node..node + 4].copy_from_slice(b"SNOD");
            v[node + 4] = 1;
            put16(v, node + 6, n as u16);
            for (i, (name, item)) in items.by_ref().take(n).enumerate() {
                v[data + offset..data + offset + name.len()].copy_from_slice(name.as_bytes());
                item.symbol(v, node + 8 + i * 40, offset);
                high = offset;
                offset += align(name.len() + 1);
            }
            (node, high)
        });
        Ok(Object {
            address,
            group: Some((tree, heap)),
        })
    }

    fn dataset(
        &mut self,
        path: &str,
        shape: &[usize],
        ty: &[u8; 24],
        raw: usize,
        length: usize,
    ) -> io::Result<()> {
        let (group, name) = path
            .trim_start_matches('/')
            .rsplit_once('/')
            .ok_or_else(invalid)?;
        check(group.split('/').all(|s| !s.is_empty()) && !name.is_empty())?;
        let v = &mut self.bytes;
        let address = alloc(v, 16);
        v[address] = 1;
        put16(v, address + 2, 4);
        put32(v, address + 4, 1);
        let mut dims = vec![0; 8 + 16 * shape.len()];
        dims[0] = 1;
        dims[1] = shape.len() as u8;
        dims[2] = 1;
        for (i, n) in shape.iter().chain(shape).enumerate() {
            put64(&mut dims, 8 + i * 8, *n)
        }
        message(v, 1, false, &dims);
        message(v, 3, true, ty);
        message(
            v,
            5,
            true,
            &[2, 2, if ty == &STRING { 0 } else { 2 }, 1, 0, 0, 0, 0],
        );
        let mut layout = [0; 24];
        layout[0] = 3;
        layout[1] = 1;
        put64(&mut layout, 2, raw);
        put64(&mut layout, 10, length);
        message(v, 8, true, &layout);
        let size = (v.len() - address - 16) as u32;
        put32(v, address + 8, size);
        let old = self.groups.entry(group.to_owned()).or_default().insert(
            name.to_owned(),
            Object {
                address,
                group: None,
            },
        );
        check(old.is_none())
    }

    pub(crate) fn makeStringArray(&mut self, path: &str, items: &[&str]) -> io::Result<()> {
        let length = 16 * items.len();
        let raw = alloc(&mut self.bytes, length);
        for (i, s) in items.iter().enumerate() {
            check(s.len() <= u32::MAX as usize && !s.as_bytes().contains(&0))?;
            let len = 16 + align(s.len());
            if self.index == u16::MAX || self.remaining < len {
                let size = 4096.max(16 + len);
                let p = alloc(&mut self.bytes, size);
                self.bytes[p..p + 4].copy_from_slice(b"GCOL");
                self.bytes[p + 4] = 1;
                put64(&mut self.bytes, p + 8, size);
                self.heap = p;
                self.next = p + 16;
                self.remaining = size - 16;
                self.index = 0;
            }
            self.index += 1;
            let v = &mut self.bytes;
            let pos = self.next;
            put16(v, pos, self.index);
            put64(v, pos + 8, s.len());
            v[pos + 16..pos + 16 + s.len()].copy_from_slice(s.as_bytes());
            self.next += len;
            self.remaining -= len;
            if self.remaining >= 16 {
                put64(v, self.next + 8, self.remaining)
            }
            let p = raw + i * 16;
            put32(v, p, s.len() as u32);
            put64(v, p + 4, self.heap);
            put32(v, p + 12, u32::from(self.index));
        }
        self.dataset(path, &[items.len()], &STRING, raw, length)
    }

    pub(crate) fn makeDoubleMatrix(
        &mut self,
        path: &str,
        rows: usize,
        cols: usize,
        values: impl Iterator<Item = f64>,
    ) -> io::Result<()> {
        let count = rows.checked_mul(cols).ok_or_else(invalid)?;
        self.writeDoubles(path, &[rows, cols], count, values)
    }

    pub(crate) fn makeDoubleArray(&mut self, path: &str, values: &[f64]) -> io::Result<()> {
        self.writeDoubles(path, &[values.len()], values.len(), values.iter().copied())
    }

    fn writeDoubles(
        &mut self,
        path: &str,
        shape: &[usize],
        count: usize,
        values: impl Iterator<Item = f64>,
    ) -> io::Result<()> {
        let n = count.checked_mul(8).ok_or_else(invalid)?;
        let raw = self.bytes.len();
        self.bytes.try_reserve(n).map_err(|_| invalid())?;
        for v in values {
            self.bytes.extend_from_slice(&v.to_le_bytes())
        }
        check(self.bytes.len() - raw == n)?;
        self.dataset(path, shape, &DOUBLE, raw, n)
    }

    pub(crate) fn close(self, file: &Path) -> io::Result<()> {
        fs::write(file, self.finish()?)
    }

    // HDF5File.open(CREATE) can replace an empty directory at the exact
    // output path. Finish encoding first. Never recursively remove contents
    // or follow a directory symlink. Reopen exclusively after removing it.
    pub(crate) fn closePanel(self, file: &Path) -> io::Result<()> {
        use std::io::Write;
        let bytes = self.finish()?;
        match fs::symlink_metadata(file) {
            Ok(info) if info.is_dir() => fs::remove_dir(file)?,
            Ok(info) if info.is_file() => return fs::write(file, bytes),
            Ok(_) => return Err(Error::new(ErrorKind::InvalidInput, "Expected an ordinary panel output file")),
            Err(e) if e.kind() == ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
        fs::File::create_new(file)?.write_all(&bytes)
    }

    fn finish(mut self) -> io::Result<Vec<u8>> {
        let mut groups = BTreeMap::new();
        let mut pending = std::mem::take(&mut self.groups);
        // Emit subgroups first, preserving sorted order for flat count-table files.
        let mut nested = pending
            .keys()
            .filter(|k| k.contains('/'))
            .cloned()
            .collect::<Vec<_>>();
        while let Some(path) = nested.pop() {
            let (parent, name) = path.rsplit_once('/').ok_or_else(invalid)?;
            let group = self.group(pending.remove(&path).ok_or_else(invalid)?)?;
            if parent.contains('/') && !pending.contains_key(parent) {
                nested.push(parent.to_owned());
                nested.sort();
            }
            let old = pending
                .entry(parent.to_owned())
                .or_default()
                .insert(name.to_owned(), group);
            check(old.is_none())?;
        }
        for (name, children) in pending {
            groups.insert(name, self.group(children)?);
        }
        let root = self.group(groups)?;
        let len = self.bytes.len();
        let v = &mut self.bytes;
        v[..8].copy_from_slice(MAGIC);
        v[13] = 8;
        v[14] = 8;
        put16(v, 16, 4);
        put16(v, 18, 16);
        v[32..40].fill(255);
        put64(v, 40, len);
        v[48..56].fill(255);
        root.symbol(v, 56, 0);
        Ok(self.bytes)
    }
}

#[derive(Clone, Copy)]
struct Block<'a>(&'a [u8]);
impl<'a> Block<'a> {
    fn slice(self, p: usize, n: usize) -> io::Result<Self> {
        self.0
            .get(p..)
            .and_then(|b| b.get(..n))
            .map(Self)
            .ok_or_else(invalid)
    }
    fn bytes<const N: usize>(self, p: usize) -> io::Result<[u8; N]> {
        self.slice(p, N)?.0.try_into().map_err(|_| invalid())
    }
    fn short(self, p: usize) -> io::Result<usize> {
        Ok(u16::from_le_bytes(self.bytes(p)?) as usize)
    }
    fn int(self, p: usize) -> io::Result<usize> {
        Ok(u32::from_le_bytes(self.bytes(p)?) as usize)
    }
    fn address(self, p: usize) -> io::Result<usize> {
        usize::try_from(u64::from_le_bytes(self.bytes(p)?)).map_err(|_| invalid())
    }
    fn signature(self, s: &[u8]) -> io::Result<()> {
        check(self.0.starts_with(s))
    }
    fn symbol_name(self, offset: usize) -> io::Result<&'a [u8]> {
        let tail = self.0.get(offset..).ok_or_else(invalid)?;
        let len = tail.iter().position(|&b| b == 0).ok_or_else(invalid)?;
        Ok(&tail[..len])
    }
}

pub(crate) struct HDF5File(Vec<u8>);
impl HDF5File {
    pub(crate) fn open(file: &Path) -> io::Result<Self> {
        let data = fs::read(file)?;
        let b = Block(&data);
        if !data.starts_with(MAGIC) {
            return Err(Error::new(ErrorKind::InvalidInput, "Not an HDF5 file"));
        }
        check(
            b.bytes::<8>(8)? == [0, 0, 0, 0, 0, 8, 8, 0]
                && b.address(24)? == 0
                && b.address(40)? == data.len(),
        )?;
        Ok(Self(data))
    }
    fn message(&self, object: usize, kind: usize) -> io::Result<Block<'_>> {
        let file = Block(&self.0);
        let header = file.slice(object, 16)?;
        header.signature(&[1])?;
        let body = file.slice(object + 16, header.int(8)?)?;
        let mut pos = 0;
        for _ in 0..header.short(2)? {
            let h = body.slice(pos, 8)?;
            let len = h.short(2)?;
            let payload = body.slice(pos + 8, len)?;
            if h.short(0)? == kind {
                return Ok(payload);
            }
            pos += 8 + len;
        }
        Err(invalid())
    }
    fn lookup(&self, group: usize, name: &str) -> io::Result<Option<usize>> {
        let file = Block(&self.0);
        let links = self.message(group, 17)?;
        let heap = file.slice(links.address(8)?, 32)?;
        heap.signature(b"HEAP\0")?;
        let names = file.slice(heap.address(24)?, heap.address(8)?)?;
        let target = name.as_bytes();
        let mut address = links.address(0)?;
        let mut expected_level = None;
        let node = loop {
            let tree = file.slice(address, 32)?;
            tree.signature(b"TREE\0")?;
            let level = tree.0[5];
            if let Some(expected) = expected_level {
                check(level == expected)?;
            }
            let children = tree.short(6)?;
            check(children <= 2 * file.short(18)?)?;
            if children == 0 {
                check(level == 0 && expected_level.is_none())?;
                return Ok(None);
            }
            let pairs = file.slice(address + 32, 16 * children)?;
            // Keys are heap offsets, ordered by the bytes of the names,
            // not by their offsets or by the numeric suffix of chunk_N.
            let (mut lo, mut hi) = (0, children);
            while lo < hi {
                let mid = (lo + hi) / 2;
                let upper = names.symbol_name(pairs.address(16 * mid + 8)?)?;
                if upper < target {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if lo == children {
                return Ok(None);
            }
            address = pairs.address(16 * lo)?;
            if level == 0 {
                break address;
            }
            // Requiring a one-level descent also bounds malformed cycles.
            expected_level = Some(level - 1);
        };
        let h = file.slice(node, 8)?;
        h.signature(b"SNOD\x01")?;
        let count = h.short(6)?;
        check(count <= 2 * file.short(16)?)?;
        let entries = file.slice(node + 8, 40 * count)?;
        for p in (0..entries.0.len()).step_by(40) {
            if names.symbol_name(entries.address(p)?)? == target {
                return entries.address(p + 8).map(Some);
            }
        }
        Ok(None)
    }
    fn findObject(&self, path: &str) -> io::Result<Option<usize>> {
        let mut object = Block(&self.0).address(64)?;
        for component in path.trim_start_matches('/').split('/') {
            let Some(next) = self.lookup(object, component)? else {
                return Ok(None);
            };
            object = next;
        }
        Ok(Some(object))
    }
    pub(crate) fn isPresent(&self, path: &str) -> io::Result<bool> {
        Ok(self.findObject(path)?.is_some())
    }
    fn dataset(
        &self,
        path: &str,
        kind: &[u8; 24],
        rank: usize,
    ) -> io::Result<(usize, usize, Block<'_>)> {
        let file = Block(&self.0);
        let object = self.findObject(path)?.ok_or_else(invalid)?;
        let dims = self.message(object, 1)?;
        dims.signature(&[1, rank as u8])?;
        let rows = dims.address(8)?;
        let cols = if rank == 1 { 1 } else { dims.address(16)? };
        let count = rows.checked_mul(cols).ok_or_else(invalid)?;
        let datatype = self.message(object, 3)?;
        datatype.signature(kind)?;
        let layout = self.message(object, 8)?;
        layout.signature(&[3, 1])?;
        let size = count.checked_mul(datatype.int(4)?).ok_or_else(invalid)?;
        check(layout.address(10)? == size)?;
        Ok((rows, cols, file.slice(layout.address(2)?, size)?))
    }

    pub(crate) fn readStringArray(&self, path: &str) -> io::Result<Vec<&str>> {
        let (rows, _, ids) = self.dataset(path, &STRING, 1)?;
        let file = Block(&self.0);
        let mut heaps = BTreeMap::new();
        let mut names = Vec::with_capacity(rows);
        for i in 0..rows {
            let p = i * 16;
            let addr = ids.address(p + 4)?;
            if let std::collections::btree_map::Entry::Vacant(entry) = heaps.entry(addr) {
                let h = file.slice(addr, 16)?;
                h.signature(b"GCOL\x01")?;
                let heap = file.slice(addr, h.address(8)?)?;
                let mut index = BTreeMap::new();
                let mut offset = 16;
                while offset + 16 <= heap.0.len() {
                    let k = heap.short(offset)?;
                    if k == 0 {
                        break;
                    }
                    let len = heap.address(offset + 8)?;
                    let data = heap.slice(offset + 16, len)?;
                    check(index.insert(k, data.0).is_none())?;
                    offset += 16 + align(len);
                }
                entry.insert(index);
            }
            let b = heaps[&addr].get(&ids.int(p + 12)?).ok_or_else(invalid)?;
            check(b.len() == ids.int(p)?)?;
            names.push(std::str::from_utf8(b).map_err(|_| invalid())?);
        }
        Ok(names)
    }
    pub(crate) fn readDouble(&self, path: &str) -> io::Result<f64> {
        let (n, _, values) = self.dataset(path, &DOUBLE, 1)?;
        check(n == 1)?;
        Ok(f64::from_le_bytes(values.bytes(0)?))
    }
    pub(crate) fn readDoubleArray(&self, path: &str) -> io::Result<Vec<f64>> {
        let (n, _, values) = self.dataset(path, &DOUBLE, 1)?;
        (0..n)
            .map(|i| Ok(f64::from_le_bytes(values.bytes(i * 8)?)))
            .collect()
    }
    pub(crate) fn readDoubleRows(&self, path: &str) -> io::Result<Vec<Vec<f64>>> {
        let (rows, cols, values) = self.dataset(path, &DOUBLE, 2)?;
        check(rows != 0 && cols != 0)?;
        let matrix = Matrix { cols, values };
        (0..rows)
            .map(|row| (0..cols).map(|col| matrix.get(row, col)).collect())
            .collect()
    }
    pub(crate) fn readDoubleMatrix(&self, path: &str, rows: usize) -> io::Result<Matrix<'_>> {
        let (n, cols, values) = self.dataset(path, &DOUBLE, 2)?;
        check(n == rows && cols != 0)?;
        Ok(Matrix { cols, values })
    }
}

pub(crate) struct Matrix<'a> {
    pub(crate) cols: usize,
    values: Block<'a>,
}
impl Matrix<'_> {
    pub(crate) fn get(&self, row: usize, col: usize) -> io::Result<f64> {
        let index = row
            .checked_mul(self.cols)
            .and_then(|p| p.checked_add(col))
            .ok_or_else(invalid)?;
        check(col < self.cols)?;
        Ok(f64::from_le_bytes(
            self.values
                .bytes(index.checked_mul(8).ok_or_else(invalid)?)?,
        ))
    }
}
