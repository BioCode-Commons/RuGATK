//! TableReader.java projection for ordinary GATK metadata and tab-separated records.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{borrow::Cow, collections::HashMap, fs::File, io::{BufRead, BufReader, Read}, path::Path};

pub(crate) struct DataLine<'a> {
    columns: &'a HashMap<String, usize>,
    fields: &'a [Cow<'a, str>],
    source: &'a Path,
    number: usize,
}

fn formatException(source: &Path, number: usize, msg: &str) -> Failure {
    user(format!("Bad input: format error in '{}' at line {number}: {msg}", source.display()))
}

impl DataLine<'_> {
    pub(crate) fn get(&self, key: &str) -> HtsResult<&str> {
        let index = self.columns.get(key).ok_or_else(||
            exception("java.lang.IllegalArgumentException", format!("there is no such column: {key}")))?;
        Ok(&self.fields[*index])
    }

    pub(crate) fn getInt(&self, key: &str) -> HtsResult<i32> {
        let raw = self.get(key)?;
        parseInt(&JStr::from(raw)).map_err(|_| formatException(self.source, self.number,
            &format!("expected int value for column {key} but found {raw}")))
    }

    pub(crate) fn getDouble(&self, key: &str) -> HtsResult<f64> {
        let raw = self.get(key)?;
        double::parseDouble(&JStr::from(raw)).map_err(|_| formatException(self.source, self.number,
            &format!("expected int value for column {key} but found {raw}")))
    }
}

// Ordinary tables need no field allocations. OpenCSV also quotes sample
// names and contigs containing a quote, backslash or embedded tab.
fn parseRow(line: &str) -> HtsResult<Vec<Cow<'_, str>>> {
    if !line.contains(['"', '\\']) {
        return Ok(line.split('\t').map(Cow::Borrowed).collect());
    }
    let mut row = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\t' if !quoted => row.push(Cow::Owned(std::mem::take(&mut field))),
            '"' if quoted && chars.peek() == Some(&'"') => { chars.next(); field.push('"'); }
            '"' => quoted = !quoted,
            '\\' if matches!(chars.peek(), Some('"' | '\\')) => field.push(chars.next().unwrap()),
            '\\' => (),
            _ => field.push(c),
        }
    }
    if quoted {
        return Err(Failure(69, "Multi-line quoted table fields are not available.".into()));
    }
    row.push(Cow::Owned(field));
    Ok(row)
}

pub(crate) struct TableReader {
    source: std::path::PathBuf,
    columns: HashMap<String, usize>,
    metadata: HashMap<String, String>,
    input: BufReader<Box<dyn Read>>,
    number: usize,
}

impl TableReader {
    pub(crate) fn new(source: &Path) -> HtsResult<Self> {
        let file: Box<dyn Read> = if source.to_string_lossy().ends_with(".gz") {
            IOUtil::openGzipFileForReading(source).map_err(|_| Self::readFailure(source))?
        } else {
            Box::new(File::open(source).map_err(|_| Self::readFailure(source))?)
        };
        Self::fromReader(source,file)
    }

    pub(crate) fn fromReader(source: &Path, file: Box<dyn Read>) -> HtsResult<Self> {
        let mut this = Self { source: source.to_owned(), columns: HashMap::new(), metadata: HashMap::new(),
            input: BufReader::new(file), number: 0 };
        this.findAndProcessHeaderLine()?;
        Ok(this)
    }

    fn readFailure(source: &Path) -> Failure {
        user(format!("Encountered an IO exception while reading from {}.", source.display()))
    }

    fn skipCommentLines<'a>(&mut self, buf: &'a mut String) -> HtsResult<Option<Vec<Cow<'a, str>>>> {
        loop {
            buf.clear();
            let read = self.input.read_line(buf).map_err(|_| Self::readFailure(&self.source))?;
            if read == 0 { return Ok(None); }
            self.number += 1;
            let raw = buf.trim_end_matches(['\r', '\n']);
            if !raw.starts_with('#') && !raw.starts_with("\"#") { break; }
            if let Some(meta) = parseRow(raw)?.join("\t").strip_prefix("#<METADATA>") {
                let parts: Vec<_> = meta.trim_end_matches('=').split('=').collect();
                if parts.len() < 2 {
                    return Err(exception("java.lang.ArrayIndexOutOfBoundsException",
                        format!("Index {} out of bounds for length {}", parts.len(), parts.len())));
                }
                self.metadata.insert(parts[0].to_owned(), parts[1].to_owned());
            }
        }
        parseRow(buf.trim_end_matches(['\r', '\n'])).map(Some)
    }

    fn findAndProcessHeaderLine(&mut self) -> HtsResult<()> {
        let mut buf = String::new();
        let Some(columns) = self.skipCommentLines(&mut buf)? else {
            return Err(formatException(&self.source, self.number, "premature end of table: header line not found"));
        };
        for (i, name) in columns.into_iter().enumerate() {
            if self.columns.insert(name.to_string(), i).is_some() {
                return Err(user(format!("Bad input: more than one column have the same name: {name}")));
            }
        }
        Ok(())
    }

    pub(crate) fn checkColumns(&self, required: &[&str]) -> HtsResult<()> {
        for &column in required {
            if !self.columns.contains_key(column) {
                return Err(formatException(&self.source, self.number, &format!("Missing column {column}")));
            }
        }
        let count = self.columns.len();
        // The upstream table parser reports the actual count in both places.
        if count != required.len() {
            return Err(formatException(&self.source, self.number, &format!("Expected {count} columns but found {count}")));
        }
        Ok(())
    }
    pub(crate) fn getMetadata(&self, key: &str) -> Option<&str> {
        self.metadata.get(key).map(String::as_str)
    }

    pub(crate) fn toList<T>(&mut self, mut create: impl FnMut(DataLine<'_>) -> HtsResult<T>) -> HtsResult<Vec<T>> {
        let mut records = Vec::new();
        let mut buf = String::new();
        while let Some(fields) = self.skipCommentLines(&mut buf)? {
            if fields.len() != self.columns.len() {
                return Err(formatException(&self.source, self.number, &format!(
                    "mismatch between number of values in line ({}) and number of columns ({})",
                    fields.len(), self.columns.len())));
            }
            if fields.iter().enumerate().all(|(i, key)| self.columns.get(key.as_ref()) == Some(&i)) {
                continue;
            }
            records.push(create(DataLine { columns: &self.columns, fields: &fields, source: &self.source, number: self.number })?);
        }
        Ok(records)
    }
}
