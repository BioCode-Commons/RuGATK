//! Reads the ZIP32 and metadata schema emitted by the local assembly and
//! pre-filter checkpoints. Members are never interpreted as destination paths.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::operation,
    haplotype_native::Haplotype,
    off_ramp_base::Info,
    ramp_base::{RampBase, Type},
    simple_interval::SimpleInterval,
    zip_utils::ZipFile,
};
use ruhtsjdk::htsjdk::samtools::TextCigarCodec;
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::{
    collections::HashMap,
    io::{self, Write},
    path::Path,
};

fn invalid() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "Invalid ramp metadata")
}
fn int(s: &str) -> io::Result<i32> {
    integer::parseInt(&JStr::from(s)).map_err(|_| invalid())
}
pub(crate) fn score(s: &str) -> io::Result<f64> {
    double::parseDouble(&JStr::from(s)).map_err(|_| invalid())
}

/// Only JSON objects, arrays, strings, and signed int fields occur in the
/// local checkpoint metadata. Other JSON values are outside this schema.
struct Metadata<'a>(&'a [u8]);
impl Metadata<'_> {
    fn skip(&mut self) {
        self.0 = self.0.trim_ascii_start();
    }
    fn accept(&mut self, c: u8) -> bool {
        self.skip();
        if self.0.first() == Some(&c) {
            self.0 = &self.0[1..];
            true
        } else {
            false
        }
    }
    fn escapeCode(&mut self) -> io::Result<u16> {
        let bytes = self.0.get(..4).ok_or_else(invalid)?;
        let mut code = 0_u16;
        for &b in bytes {
            code = code * 16 + char::from(b).to_digit(16).ok_or_else(invalid)? as u16;
        }
        self.0 = &self.0[4..];
        Ok(code)
    }
    fn string(&mut self) -> io::Result<String> {
        if !self.accept(b'"') {
            return Err(invalid());
        }
        let mut bytes = Vec::new();
        while let Some((&c, rest)) = self.0.split_first() {
            self.0 = rest;
            match c {
                b'"' => return String::from_utf8(bytes).map_err(|_| invalid()),
                b'\\' => {
                    let (&escaped, rest) = self.0.split_first().ok_or_else(invalid)?;
                    self.0 = rest;
                    match escaped {
                        b'"' | b'/' | b'\\' => bytes.push(escaped),
                        b'b' => bytes.push(8),
                        b't' => bytes.push(9),
                        b'n' => bytes.push(10),
                        b'f' => bytes.push(12),
                        b'r' => bytes.push(13),
                        b'u' => {
                            let first = self.escapeCode()?;
                            let code = if (0xd800..=0xdbff).contains(&first) {
                                self.0 = self.0.strip_prefix(br"\u").ok_or_else(invalid)?;
                                let second = self.escapeCode()?;
                                if !(0xdc00..=0xdfff).contains(&second) {
                                    return Err(invalid());
                                }
                                0x10000
                                    + (u32::from(first - 0xd800) << 10)
                                    + u32::from(second - 0xdc00)
                            } else {
                                u32::from(first)
                            };
                            bytes.extend_from_slice(
                                char::from_u32(code)
                                    .ok_or_else(invalid)?
                                    .encode_utf8(&mut [0; 4])
                                    .as_bytes(),
                            );
                        }
                        _ => return Err(invalid()),
                    }
                }
                0..=31 => return Err(invalid()),
                _ => bytes.push(c),
            }
        }
        Err(invalid())
    }
    fn value(&mut self, depth: u16) -> io::Result<Info> {
        if depth > 512 {
            return Err(invalid());
        }
        if self.accept(b'{') {
            let mut entries = Vec::new();
            if !self.accept(b'}') {
                loop {
                    let key = self.string()?;
                    if !self.accept(b':') || entries.iter().any(|(name, _)| *name == key) {
                        return Err(invalid());
                    }
                    entries.push((key, self.value(depth + 1)?));
                    if self.accept(b'}') {
                        break;
                    }
                    if !self.accept(b',') {
                        return Err(invalid());
                    }
                }
            }
            Ok(Info::Object(entries))
        } else if self.accept(b'[') {
            let mut rows = Vec::new();
            if !self.accept(b']') {
                loop {
                    rows.push(self.value(depth + 1)?);
                    if self.accept(b']') {
                        break;
                    }
                    if !self.accept(b',') {
                        return Err(invalid());
                    }
                }
            }
            Ok(Info::Array(rows))
        } else if self.0.first() == Some(&b'"') {
            self.string().map(Info::Text)
        } else {
            let n = self
                .0
                .iter()
                .take_while(|&&c| c.is_ascii_digit() || c == b'-')
                .count();
            let (token, rest) = self.0.split_at(n);
            self.0 = rest;
            int(std::str::from_utf8(token).map_err(|_| invalid())?).map(Info::Number)
        }
    }
}

impl Info {
    pub(crate) fn field(&self, key: &str) -> Option<&Info> {
        let Info::Object(entries) = self else {
            return None;
        };
        entries.iter().find(|(name, _)| name == key).map(|(_, v)| v)
    }
    pub fn getString(&self, key: &str) -> io::Result<&str> {
        match self.field(key) {
            Some(Info::Text(v)) => Ok(v),
            _ => Err(invalid()),
        }
    }
    pub fn getInt(&self, key: &str) -> io::Result<i32> {
        match self.field(key) {
            Some(Info::Number(v)) => Ok(*v),
            _ => Err(invalid()),
        }
    }
}

pub struct OnRampBase {
    base: RampBase,
    inputZip: ZipFile,
    regionIndex: HashMap<String, Info>,
}
impl OnRampBase {
    pub fn new(filename: &Path) -> io::Result<Self> {
        let mut ramp = Self {
            base: RampBase::new(filename, Type::OnRamp),
            inputZip: ZipFile::open(filename)?,
            regionIndex: HashMap::new(),
        };
        let meta = ramp.getEntry(None, "info.json")?;
        let mut parser = Metadata(&meta);
        let Info::Object(fields) = parser.value(0)? else {
            return Err(invalid());
        };
        parser.skip();
        if !parser.0.is_empty() {
            return Err(invalid());
        }
        let Some((_, Info::Array(rows))) = fields.into_iter().find(|(k, _)| k == "regions") else {
            return Err(invalid());
        };
        for r in rows {
            let key = Self::regionKey(&r)?;
            ramp.regionIndex.insert(key, r);
        }
        Ok(ramp)
    }
    pub fn getType(&self) -> Type {
        self.base.getType()
    }
    fn regionKey(json: &Info) -> io::Result<String> {
        Ok(format!(
            "{}:{}-{}",
            json.getString("contig")?,
            json.getInt("start")?,
            json.getInt("end")?
        ))
    }
    pub(crate) fn copyEntry(
        &mut self,
        loc: Option<&SimpleInterval>,
        name: &str,
        out: impl Write,
    ) -> io::Result<()> {
        match loc {
            Some(x) => self.inputZip.copyTo(
                &format!("{}/{}", RampBase::getLocFilenameSuffix(x), name),
                out,
            ),
            None => self.inputZip.copyTo(name, out),
        }
    }
    pub fn getEntry(&mut self, loc: Option<&SimpleInterval>, name: &str) -> io::Result<Vec<u8>> {
        let mut bytes = Vec::new();
        self.copyEntry(loc, name, &mut bytes)?;
        Ok(bytes)
    }
    pub fn hasRegion(&self, loc: &SimpleInterval) -> bool {
        self.regionIndex.contains_key(&loc.toString())
    }
    pub fn getRegion(&self, loc: &SimpleInterval, name: Option<&str>) -> io::Result<Option<&Info>> {
        let Some(mut obj) = self.regionIndex.get(&loc.toString()) else {
            return Ok(None);
        };
        if let Some(name) = name {
            for token in name.trim_end_matches('.').split('.') {
                let Some(child) = obj.field(token) else {
                    return Ok(None);
                };
                if !matches!(child, Info::Object(_)) {
                    return Err(invalid());
                }
                obj = child;
            }
        }
        Ok(Some(obj))
    }
    pub fn close(self) {}
}

/// The checkpoints use a header and unquoted, comma-separated fields.
pub(crate) struct CSVReader<'a> {
    columns: HashMap<&'a str, usize>,
    rows: std::str::Lines<'a>,
}
impl<'a> CSVReader<'a> {
    pub(crate) fn new(data: &'a [u8]) -> io::Result<Self> {
        let mut rows = std::str::from_utf8(data).map_err(|_| invalid())?.lines();
        let names = rows.next().ok_or_else(invalid)?;
        let columns = names
            .trim_end_matches(',')
            .split(',')
            .enumerate()
            .map(|(i, key)| (key, i))
            .collect();
        Ok(Self { columns, rows })
    }
    pub(crate) fn getColumnCount(&self) -> usize {
        self.columns.len()
    }
    pub(crate) fn getColumn(&self, name: &str) -> io::Result<usize> {
        self.columns.get(name).copied().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("no such column: {name}"),
            )
        })
    }
    pub(crate) fn next(&mut self) -> Option<Vec<&'a str>> {
        self.rows
            .next()
            .map(|s| s.trim_end_matches(',').split(',').collect())
    }
}
impl OnRampBase {
    pub fn getHaplotypes(
        &mut self,
        loc: &SimpleInterval,
        name: &str,
    ) -> io::Result<Vec<Haplotype>> {
        let data = self.getEntry(Some(loc), name)?;
        let mut reader = CSVReader::new(&data)?;
        let contig = reader.getColumn("contig")?;
        let start = reader.getColumn("start")?;
        let end = reader.getColumn("end")?;
        let reference = reader.getColumn("ref")?;
        let cigar = reader.getColumn("cigar")?;
        let bases = reader.getColumn("bases")?;
        let scoreColumn = reader.getColumn("score")?;
        let shift = reader.getColumn("alignmentStartHapwrtRef")?;
        let mut result = Vec::new();
        while let Some(row) = reader.next() {
            let get = |c: usize| row.get(c).copied().ok_or_else(invalid);
            let mut h = Haplotype::new(get(bases)?.as_bytes(), int(get(reference)?)? != 0)
                .map_err(|_| invalid())?;
            h.setGenomeLocation(
                SimpleInterval::new(Some(get(contig)?), int(get(start)?)?, int(get(end)?)?)
                    .map_err(|_| invalid())?,
            );
            h.setScore(score(get(scoreColumn)?)?);
            let ops = TextCigarCodec::decode(get(cigar)?).map_err(|_| invalid())?;
            let elements = ops
                .getCigarElements()
                .iter()
                .map(|e| operation(e.getOperator().enumToCharacter(), e.getLength()))
                .collect::<Vec<_>>();
            h.setCigar(&elements).map_err(|_| invalid())?;
            h.setAlignmentStartHapwrtRef(int(get(shift)?)?);
            result.push(h);
        }
        Ok(result)
    }
}
