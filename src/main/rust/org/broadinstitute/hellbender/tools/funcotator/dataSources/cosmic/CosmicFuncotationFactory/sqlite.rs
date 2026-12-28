//! Read-only lookup for the immutable UTF-8 Cosmic.db built by
//! scripts/funcotator/data_sources/cosmic/createSqliteCosmicDb.sh.
//! The single supported query is GeneIndex equality followed by rowid lookup.
//! Layout: https://www.sqlite.org/fileformat2.html (sections 1.6 and 2).
use std::{
    borrow::Cow,
    cmp::Ordering,
    fs::File,
    io::{self, Read, Seek, SeekFrom},
    path::Path,
    sync::Arc,
};

type Result<T> = io::Result<T>;
const MAX_RECORD: usize = 16 * 1024 * 1024;
const MAX_DEPTH: usize = 32;
const CACHE_BYTES: usize = 4 * 1024 * 1024;

fn invalid() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "Invalid COSMIC database")
}

fn unsupported() -> io::Error {
    io::Error::new(io::ErrorKind::Unsupported, "Unsupported COSMIC database layout")
}

fn take<'a>(src: &mut &'a [u8], n: usize) -> Result<&'a [u8]> {
    let (value, rest) = src.split_at_checked(n).ok_or_else(invalid)?;
    *src = rest;
    Ok(value)
}

fn word(src: &[u8]) -> Result<u32> {
    Ok(u32::from_be_bytes(src.first_chunk().copied().ok_or_else(invalid)?))
}

fn short(src: &[u8]) -> Result<usize> {
    Ok(u16::from_be_bytes(src.first_chunk().copied().ok_or_else(invalid)?) as usize)
}

fn varint(src: &mut &[u8]) -> Result<u64> {
    let mut value = 0;
    for _ in 0..8 {
        let byte = take(src, 1)?[0];
        value = (value << 7) | u64::from(byte & 127);
        if byte < 128 {
            return Ok(value);
        }
    }
    Ok((value << 8) | u64::from(take(src, 1)?[0]))
}

fn length(src: &mut &[u8]) -> Result<usize> {
    usize::try_from(varint(src)?).map_err(|_| invalid())
}

#[derive(Clone, Copy)]
enum Value<'a> {
    Null,
    Text(&'a str),
    Integer(i64),
    Other,
}

impl<'a> Value<'a> {
    fn text(self) -> Result<&'a str> {
        match self {
            Self::Text(s) => Ok(s),
            _ => Err(unsupported()),
        }
    }

    fn integer(self) -> Result<i64> {
        match self {
            Self::Integer(n) => Ok(n),
            _ => Err(unsupported()),
        }
    }
}

// Decode only the requested columns. Positions are distinct, in any order.
fn fields<const N: usize>(record: &[u8], indices: [usize; N]) -> Result<[Value<'_>; N]> {
    let mut serial = record;
    let header = length(&mut serial)?;
    let used = record.len() - serial.len();
    let mut serial = record.get(used..header).ok_or_else(invalid)?;
    let mut data = &record[header..];
    let mut result = [Value::Null; N];
    let mut count = 0;
    let mut column = 0;
    while !serial.is_empty() {
        let code = length(&mut serial)?;
        let size = match code {
            0 | 8 | 9 => 0,
            1..=4 => code,
            5 => 6,
            6 | 7 => 8,
            10 | 11 => return Err(invalid()),
            _ => (code - 12) / 2,
        };
        let bytes = take(&mut data, size)?;
        if let Some(position) = indices.iter().position(|&col| col == column) {
            result[position] = match code {
                0 => Value::Null,
                1..=6 => {
                    let sign = if bytes[0] & 128 != 0 { -1i64 } else { 0i64 };
                    Value::Integer(bytes.iter().fold(sign, |n, &b| (n << 8) | i64::from(b)))
                }
                8 | 9 => Value::Integer((code - 8) as i64),
                n if n >= 13 && n % 2 == 1 => Value::Text(
                    std::str::from_utf8(bytes).map_err(|_| invalid())?
                ),
                _ => Value::Other,
            };
            count += 1;
            if count == N {
                return Ok(result);
            }
        }
        column += 1;
    }
    Err(unsupported())
}

struct Pages {
    file: File,
    size: usize,
    usable: usize,
    count: u32,
    cache: Vec<Option<(u32, Arc<[u8]>)>>,
}

impl Pages {
    fn open(path: &Path) -> Result<Self> {
        let mut file = File::open(path)?;
        let mut h = [0; 100];
        file.read_exact(&mut h)?;
        if &h[..16] != b"SQLite format 3\0" {
            return Err(invalid());
        }
        let size = match short(&h[16..])? {
            1 => 65536,
            n if n >= 512 && n.is_power_of_two() => n,
            _ => return Err(invalid()),
        };
        let usable = size - h[20] as usize;
        let count = word(&h[28..])?;
        if usable < 480 || count == 0 || u64::from(count) * size as u64 != file.metadata()?.len()
            || h[24..28] != h[92..96] || h[21..24] != [64, 32, 32]
        {
            return Err(invalid());
        }
        if h[18..20] != [1, 1] || word(&h[56..])? != 1 {
            return Err(unsupported());
        }
        for suffix in ["-wal", "-journal"] {
            let mut side = path.as_os_str().to_owned();
            side.push(suffix);
            if Path::new(&side).try_exists()? {
                return Err(unsupported());
            }
        }
        Ok(Self { file, size, usable, count, cache: vec![None; CACHE_BYTES / size] })
    }

    fn read(&mut self, id: u32) -> Result<Arc<[u8]>> {
        if id == 0 || id > self.count {
            return Err(invalid());
        }
        let slot = id as usize % self.cache.len();
        if let Some((number, bytes)) = &self.cache[slot] {
            if *number == id {
                return Ok(Arc::clone(bytes));
            }
        }
        self.file.seek(SeekFrom::Start(u64::from(id - 1) * self.size as u64))?;
        let mut bytes = vec![0; self.usable];
        self.file.read_exact(&mut bytes)?;
        let page: Arc<[u8]> = bytes.into();
        self.cache[slot] = Some((id, Arc::clone(&page)));
        Ok(page)
    }

    fn payload<'a>(&mut self, mut cell: &'a [u8], n: usize, index: bool) -> Result<Cow<'a, [u8]>> {
        let u = self.usable;
        let max = if index { (u - 12) * 64 / 255 - 23 } else { u - 35 };
        if n <= max {
            return Ok(Cow::Borrowed(take(&mut cell, n)?));
        }
        if n > MAX_RECORD {
            return Err(unsupported());
        }
        let min = (u - 12) * 32 / 255 - 23;
        let k = min + (n - min) % (u - 4);
        let local = if k <= max { k } else { min };
        let mut bytes = Vec::with_capacity(n);
        bytes.extend_from_slice(take(&mut cell, local)?);
        let mut next = word(cell)?;
        while bytes.len() < n {
            let overflow = self.read(next)?;
            next = word(&overflow)?;
            let len = (n - bytes.len()).min(u - 4);
            bytes.extend_from_slice(&overflow[4..4 + len]);
        }
        if next != 0 { return Err(invalid()); }
        Ok(Cow::Owned(bytes))
    }
}

struct Page {
    bytes: Arc<[u8]>,
    leaf: bool,
    ptr: usize,
    count: usize,
}

impl Page {
    fn new(pages: &mut Pages, id: u32, index: bool) -> Result<Self> {
        let bytes = pages.read(id)?;
        let start = if id == 1 { 100 } else { 0 };
        let leaf = match (index, bytes[start]) {
            (true, 10) | (false, 13) => true,
            (true, 2) | (false, 5) => false,
            _ => return Err(invalid()),
        };
        let ptr = start + if leaf { 8 } else { 12 };
        let count = short(&bytes[start + 3..])?;
        if ptr + 2 * count > bytes.len() {
            return Err(invalid());
        }
        Ok(Self { bytes, leaf, ptr, count })
    }

    fn cell(&self, i: usize) -> Result<&[u8]> {
        if i >= self.count { return Err(invalid()); }
        let offset = short(&self.bytes[self.ptr + 2 * i..])?;
        if offset < self.ptr + 2 * self.count { return Err(invalid()); }
        self.bytes.get(offset..).ok_or_else(invalid)
    }

    fn child(&self, i: usize) -> Result<u32> {
        if self.leaf { return Err(invalid()); }
        if i == self.count {
            word(&self.bytes[self.ptr - 4..])
        } else {
            word(self.cell(i)?)
        }
    }

    fn tableCell(&self, i: usize) -> Result<(i64, usize, &[u8])> {
        let mut cell = self.cell(i)?;
        let size = if self.leaf {
            length(&mut cell)?
        } else {
            take(&mut cell, 4)?;
            0
        };
        Ok((varint(&mut cell)? as i64, size, cell))
    }

    fn indexKey(&self, pages: &mut Pages, i: usize, gene: &str) -> Result<(Ordering, i64)> {
        let mut cell = self.cell(i)?;
        if !self.leaf { take(&mut cell, 4)?; }
        let size = length(&mut cell)?;
        let payload = pages.payload(cell, size, true)?;
        let [key, row] = fields(&payload, [0, 1])?;
        let cmp = match key {
            Value::Null => Ordering::Less,
            _ => key.text()?.cmp(gene),
        };
        Ok((cmp, row.integer()?))
    }
}

// CREATE TABLE AS SELECT and CREATE INDEX emit only identifiers, separators,
// and type names here. Do not interpret general SQL or silently accept
// expression indexes, non-binary collations, partial indexes or custom views.
fn tokens(sql: &str) -> Result<Vec<String>> {
    let mut result = Vec::new();
    let mut input = sql.trim().trim_end_matches(';').trim();
    while !input.is_empty() {
        let first = input.as_bytes()[0];
        if first == b'"' {
            input = &input[1..];
            let mut name = String::new();
            loop {
                let (front, back) = input.split_once('"').ok_or_else(unsupported)?;
                name.push_str(front);
                if let Some(more) = back.strip_prefix('"') {
                    name.push('"');
                    input = more;
                } else {
                    input = back;
                    break;
                }
            }
            result.push(name.to_ascii_lowercase());
        } else if b"(),".contains(&first) {
            result.push(input[..1].to_owned());
            input = &input[1..];
        } else {
            let len = input.find(|c: char| c.is_whitespace() || "(),".contains(c))
                .unwrap_or(input.len());
            if len == 0 { return Err(unsupported()); }
            result.push(input[..len].to_ascii_lowercase());
            input = &input[len..];
        }
        input = input.trim_start();
    }
    Ok(result)
}

struct Columns {
    positions: [usize; 3],
    names: Vec<String>,
}

fn columns(sql: &str) -> Result<Columns> {
    let t = tokens(sql)?;
    if t.len() < 6 || t[..4] != ["create", "table", "cosmic", "("] || t[t.len() - 1] != ")" {
        return Err(unsupported());
    }
    let mut result = [usize::MAX; 3];
    let mut names = Vec::new();
    for (index, column) in t[4..t.len() - 1].split(|s| s == ",").enumerate() {
        if column.len() != 2 || column[1] != "text" {
            return Err(unsupported());
        }
        names.push(column[0].clone());
        let requested = ["gene name", "mutation genome position", "mutation aa"];
        if let Some(i) = requested.iter().position(|&name| name == column[0]) {
            if result[i] != usize::MAX { return Err(invalid()); }
            result[i] = index;
        }
    }
    if result.contains(&usize::MAX) { return Err(unsupported()); }
    Ok(Columns { positions: result, names })
}

#[derive(Default)]
struct Schema {
    table: Option<(u32, Columns)>,
    index: Option<u32>,
    pages: usize,
}

impl Schema {
    fn visit(&mut self, pages: &mut Pages, page: u32, depth: usize) -> Result<()> {
        if depth >= MAX_DEPTH || self.pages >= 256 { return Err(invalid()); }
        self.pages += 1;
        let page = Page::new(pages, page, false)?;
        if !page.leaf {
            for i in 0..=page.count {
                self.visit(pages, page.child(i)?, depth + 1)?;
            }
            return Ok(());
        }
        for i in 0..page.count {
            let (_, size, cell) = page.tableCell(i)?;
            let record = pages.payload(cell, size, false)?;
            let [kind, name, owner, root, sql] = fields(&record, [0, 1, 2, 3, 4])?;
            if !owner.text()?.eq_ignore_ascii_case("cosmic") { continue; }
            let root = u32::try_from(root.integer()?).map_err(|_| invalid())?;
            match (kind.text()?, name.text()?) {
                ("table", "Cosmic") if self.table.is_none() => {
                    self.table = Some((root, columns(sql.text()?)?));
                }
                ("index", "GeneIndex") if self.index.is_none() => {
                    if tokens(sql.text()?)? != [
                        "create", "index", "geneindex", "on", "cosmic", "(", "gene name", ")"
                    ] { return Err(unsupported()); }
                    self.index = Some(root);
                }
                _ => return Err(unsupported()),
            }
        }
        Ok(())
    }
}

pub(super) struct Database {
    pages: Pages,
    table: u32,
    index: u32,
    columns: Columns,
}

impl Database {
    pub(super) fn open(path: &Path) -> Result<Self> {
        let mut pages = Pages::open(path)?;
        let mut schema = Schema::default();
        schema.visit(&mut pages, 1, 0)?;
        let (table, columns) = schema.table.ok_or_else(unsupported)?;
        let index = schema.index.ok_or_else(unsupported)?;
        Ok(Self { pages, table, index, columns })
    }

    pub(super) fn for_gene(
        &mut self, gene: &str, mut visit: impl FnMut(&str, &str) -> Result<()>,
    ) -> Result<()> {
        // The JDBC query uses double quotes. SQLite resolves a quoted
        // column or rowid before treating it as a string constant.
        if self.columns.names.iter().any(|name| gene.eq_ignore_ascii_case(name))
            || ["rowid", "_rowid_", "oid"].iter().any(|name| gene.eq_ignore_ascii_case(name))
        {
            return Err(unsupported());
        }
        let mut cursor = Cursor { gene, last: None, visit: &mut visit };
        self.scan(self.index, 0, &mut cursor)
    }

    // Interior index entries are real rows. Visit the left subtree before
    // emitting its separator and stop once the next key exceeds the gene.
    fn scan(&mut self, id: u32, depth: usize, cursor: &mut Cursor<'_>) -> Result<()> {
        if depth >= MAX_DEPTH { return Err(invalid()); }
        let page = Page::new(&mut self.pages, id, true)?;
        if !page.leaf && page.count == 0 { return Err(invalid()); }
        let (mut lo, mut hi) = (0, page.count);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if page.indexKey(&mut self.pages, mid, cursor.gene)?.0 == Ordering::Less {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        if !page.leaf {
            self.scan(page.child(lo)?, depth + 1, cursor)?;
        }
        for i in lo..page.count {
            let (cmp, rowid) = page.indexKey(&mut self.pages, i, cursor.gene)?;
            match cmp {
                Ordering::Greater => break,
                Ordering::Less => return Err(invalid()),
                Ordering::Equal => {}
            }
            if cursor.last.is_some_and(|last| rowid <= last) { return Err(invalid()); }
            cursor.last = Some(rowid);
            self.visit_row(rowid, cursor)?;
            if !page.leaf {
                self.scan(page.child(i + 1)?, depth + 1, cursor)?;
            }
        }
        Ok(())
    }

    fn visit_row(&mut self, rowid: i64, cursor: &mut Cursor<'_>) -> Result<()> {
        let mut id = self.table;
        for _ in 0..MAX_DEPTH {
            let page = Page::new(&mut self.pages, id, false)?;
            let (mut lo, mut hi) = (0, page.count);
            while lo < hi {
                let mid = (lo + hi) / 2;
                if page.tableCell(mid)?.0 < rowid {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            if !page.leaf {
                id = page.child(lo)?;
                continue;
            }
            let (key, size, cell) = page.tableCell(lo)?;
            if key != rowid { return Err(invalid()); }
            let record = self.pages.payload(cell, size, false)?;
            let [gene, genomic, protein] = fields(&record, self.columns.positions)?;
            if gene.text()? != cursor.gene { return Err(invalid()); }
            let change = if matches!(protein, Value::Null) { "" } else { protein.text()? };
            return (cursor.visit)(genomic.text()?, change);
        }
        Err(invalid())
    }
}

struct Cursor<'a> {
    gene: &'a str,
    last: Option<i64>,
    visit: &'a mut dyn FnMut(&str, &str) -> Result<()>,
}
