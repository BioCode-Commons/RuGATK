//! Local TableReader with physical line numbers and borrowed fields for ordinary TSV rows.
#![allow(non_snake_case)]
pub use crate::data_line::ReadDataLine as DataLine;
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    table_column_collection::TableColumnCollection,
    table_utils::{COLUMN_SEPARATOR, COLUMN_SEPARATOR_STRING, COMMENT_PREFIX, ESCAPE_CHARACTER, QUOTE_CHARACTER},
    table_writer::METADATA_TAG,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, IOUtil};
use std::{borrow::Cow, collections::HashMap, fs::File, io::Read, path::{Path, PathBuf}};

pub(crate) fn formatException(source: Option<&Path>, number: Option<i32>, msg: &str) -> Failure {
    let Some(n) = number else {
        return user(format!("Bad input: format error: {msg}"));
    };
    match source {
        Some(path) => user(format!("Bad input: format error in '{}' at line {n}: {msg}", path.display())),
        None => user(format!("Bad input: format error at line {n}: {msg}")),
    }
}

// Most current readers consume tables with at most eight columns. Borrow
// those fields directly without allocating a separate vector per record.
fn inlineFields<'a>(line: &'a str, fields: &mut [Cow<'a, str>]) -> Option<usize> {
    if line.contains([QUOTE_CHARACTER, ESCAPE_CHARACTER]) {
        return None;
    }
    let mut count = 0;
    for value in line.split(COLUMN_SEPARATOR) {
        *fields.get_mut(count)? = Cow::Borrowed(value);
        count += 1;
    }
    Some(count)
}

fn isAllWhiteSpace(text: &str) -> bool {
    // Character.isWhitespace(char) in the upstream non-strict parser.
    text.encode_utf16().all(|unit| matches!(unit,
        9..=13 | 28..=32 | 0x1680 | 0x2000..=0x2006 | 0x2008..=0x200a |
        0x2028 | 0x2029 | 0x205f | 0x3000))
}

// The parser consumes the next physical line only while inside a quoted field.
// LineNumberReader strips CR, LF or CRLF and OpenCSV joins continuations with LF.
fn parseRow<'a>(
    first: &'a str,
    width: usize,
    mut continuation: impl FnMut() -> HtsResult<Option<String>>,
) -> HtsResult<Vec<Cow<'a, str>>> {
    let mut row = Vec::with_capacity(width.min(first.len() + 1));
    if !first.contains([QUOTE_CHARACTER, ESCAPE_CHARACTER]) {
        row.extend(first.split(COLUMN_SEPARATOR).map(Cow::Borrowed));
        return Ok(row);
    }
    let mut field = String::new();
    let mut quoted = false;
    let mut inField = false;
    let mut part = Cow::Borrowed(first);
    loop {
        let mut chars = part.char_indices().peekable();
        while let Some((i, c)) = chars.next() {
            match c {
                COLUMN_SEPARATOR if !quoted => {
                    row.push(Cow::Owned(std::mem::take(&mut field)));
                    inField = false;
                }
                QUOTE_CHARACTER => {
                    if (quoted || inField) && chars.peek().is_some_and(|&(_, ch)| ch == QUOTE_CHARACTER) {
                        chars.next();
                        field.push(QUOTE_CHARACTER);
                    } else {
                        quoted = !quoted;
                        // OpenCSV 3.4 keeps embedded quotes after offset 2.
                        // The offset counts UTF-16 units on this physical line.
                        if i > 2 && part.as_bytes()[i - 1] != b'\t'
                            && chars.peek().is_some_and(|&(_, ch)| ch != COLUMN_SEPARATOR)
                            && part[..i].encode_utf16().take(3).count() == 3
                        {
                            if !field.is_empty() && isAllWhiteSpace(&field) {
                                field.clear();
                            } else {
                                field.push(QUOTE_CHARACTER);
                            }
                        }
                    }
                    inField = !inField;
                }
                ESCAPE_CHARACTER => {
                    if quoted || inField {
                        if let Some((_, ch)) = chars.next_if(|&(_, ch)| ch == QUOTE_CHARACTER || ch == ESCAPE_CHARACTER) {
                            field.push(ch);
                        }
                    }
                }
                _ => {
                    field.push(c);
                    inField = true;
                }
            }
        }
        if !quoted {
            row.push(Cow::Owned(field));
            return Ok(row);
        }
        // At EOF CSVReader.readNext returns just the fields already produced
        // by parseLineMulti. No complete fields means no record.
        let Some(next) = continuation()? else { return Ok(row) };
        part = Cow::Owned(next);
        field.push('\n');
    }
}

pub struct TableReader {
    source: Option<PathBuf>,
    columns: HashMap<String, usize>,
    metadata: HashMap<String, String>,
    input: BufferedLineReader<Box<dyn Read>>,
    commentPrefix: char,
    exhausted: bool,
}

impl TableReader {
    pub fn new(source: &Path) -> HtsResult<Self> {
        Self::withCommentPrefix(source, '#')
    }

    pub fn withCommentPrefix(source: &Path, commentPrefix: char) -> HtsResult<Self> {
        let file: Box<dyn Read> = if source.to_string_lossy().ends_with(".gz") {
            IOUtil::openGzipFileForReading(source).map_err(|_| Self::readFailure(Some(source)))?
        } else {
            Box::new(File::open(source).map_err(|_| Self::readFailure(Some(source)))?)
        };
        Self::open(Some(source), file, commentPrefix)
    }

    pub fn fromReader(source: &Path, file: Box<dyn Read>) -> HtsResult<Self> {
        Self::open(Some(source), file, '#')
    }

    pub fn fromAnonymousReader(file: Box<dyn Read>) -> HtsResult<Self> {
        Self::open(None, file, '#')
    }

    fn open(source: Option<&Path>, file: Box<dyn Read>, commentPrefix: char) -> HtsResult<Self> {
        Self::fromBufferedReader(source, BufferedLineReader::new(file), commentPrefix)
    }

    /// A preceding header decoder can leave data in the buffer. Keep its
    /// cursor and physical line count when switching to TSV records.
    pub(crate) fn fromBufferedReader(
        source: Option<&Path>,
        input: BufferedLineReader<Box<dyn Read>>,
        commentPrefix: char,
    ) -> HtsResult<Self> {
        let mut this = Self {
            source: source.map(Path::to_owned),
            columns: HashMap::new(),
            metadata: HashMap::new(),
            input,
            commentPrefix,
            exhausted: false,
        };
        this.findAndProcessHeaderLine()?;
        Ok(this)
    }

    fn readFailure(source: Option<&Path>) -> Failure {
        match source {
            Some(path) => user(format!("Encountered an IO exception while reading from {}.", path.display())),
            None => user("Encountered an IO exception while reading the table."),
        }
    }

    fn formatException(&self, msg: &str) -> Failure {
        formatException(self.getSource(), Some(self.input.getLineNumber()), msg)
    }

    fn isCommentLine(&self, fields: &[Cow<'_, str>]) -> bool {
        fields.first().is_some_and(|s| s.starts_with(self.commentPrefix))
    }

    fn processCommentLine(&mut self, fields: &[Cow<'_, str>]) -> HtsResult<()> {
        let start = self.commentPrefix.len_utf8();
        if !fields[0][start..].starts_with(METADATA_TAG) {
            return Ok(());
        }
        let joined;
        let text = if fields.len() == 1 {
            fields[0].as_ref()
        } else {
            joined = fields.join(COLUMN_SEPARATOR_STRING);
            joined.as_str()
        };
        let meta = &text[start + METADATA_TAG.len()..];
        // String.split("=") drops trailing empty fields except on empty input.
        let trimmed = meta.trim_end_matches('=');
        let mut parts = trimmed.split('=');
        let key = parts.next().unwrap_or_default();
        let value = parts.next().ok_or_else(|| {
            let n = if trimmed.is_empty() && !meta.is_empty() { 0 } else { 1 };
            exception("java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {n} out of bounds for length {n}"))
        })?;
        self.metadata.insert(key.to_owned(), value.to_owned());
        Ok(())
    }

    fn isHeaderLine(&self, fields: &[Cow<'_, str>]) -> bool {
        fields.len() == self.columns.len() &&
            fields.iter().enumerate().all(|(i, key)| self.columns.get(key.as_ref()) == Some(&i))
    }

    fn readPhysicalLine(&mut self) -> HtsResult<Option<String>> {
        if self.exhausted {
            return Ok(None);
        }
        let line = self.input.readLine().map_err(|_| Self::readFailure(self.getSource()))?;
        self.exhausted = line.is_none();
        Ok(line)
    }

    fn skipCommentLines<T>(
        &mut self,
        create: impl FnOnce(&mut Self, &[Cow<'_, str>]) -> HtsResult<T>,
    ) -> HtsResult<Option<T>> {
        while let Some(raw) = self.readPhysicalLine()? {
            let mut inline: [Cow<'_, str>; 8] = [const { Cow::Borrowed("") }; 8];
            let width = self.columns.len();
            let count = if width <= inline.len() { inlineFields(&raw, &mut inline) } else { None };
            let parsed;
            let fields = if let Some(n) = count {
                &inline[..n]
            } else {
                parsed = parseRow(&raw, width, || self.readPhysicalLine())?;
                if parsed.is_empty() {
                    return Ok(None);
                }
                parsed.as_slice()
            };
            if self.isCommentLine(fields) {
                self.processCommentLine(fields)?;
            } else if !self.isHeaderLine(fields) {
                return create(self, fields).map(Some);
            }
        }
        Ok(None)
    }

    fn findAndProcessHeaderLine(&mut self) -> HtsResult<()> {
        let found = self.skipCommentLines(|table, columns| {
            for (i, name) in columns.iter().enumerate() {
                if table.columns.insert(name.to_string(), i).is_some() {
                    return Err(user(format!("Bad input: more than one column have the same name: {name}")));
                }
            }
            if table.columns.iter().any(|(name, &i)| i == 0 && name.starts_with(COMMENT_PREFIX)) {
                return Err(user("Bad input: the first column name cannot start with the comment prefix"));
            }
            Ok(())
        })?;
        found.ok_or_else(|| self.formatException("premature end of table: header line not found"))
    }

    pub fn columns(&self) -> TableColumnCollection<'_> {
        TableColumnCollection::fromIndex(&self.columns)
    }

    /// Project only the required columns and allow additional input columns.
    pub(crate) fn mandatoryColumnIndices(&self, required: &[&str]) -> HtsResult<Vec<usize>> {
        let mut indices = Vec::with_capacity(required.len());
        for &name in required {
            let Some(&index) = self.columns.get(name) else {
                let message = crate::table_utils::missingColumnMessage(
                    required, |key| self.columns.contains_key(key),
                )?;
                return Err(crate::user_exception::UserException::BadInput(message));
            };
            indices.push(index);
        }
        Ok(indices)
    }

    pub fn checkColumns(&self, required: &[&str]) -> HtsResult<()> {
        for &column in required {
            if !self.columns.contains_key(column) {
                return Err(self.formatException(&format!("Missing column {column}")));
            }
        }
        let count = self.columns.len();
        // The upstream table parser reports the actual count in both places.
        if count != required.len() {
            return Err(self.formatException(&format!("Expected {count} columns but found {count}")));
        }
        Ok(())
    }

    pub fn getMetadata(&self, key: &str) -> Option<&str> {
        self.metadata.get(key).map(String::as_str)
    }

    pub fn metadata(&self) -> &HashMap<String, String> {
        &self.metadata
    }

    pub fn getSource(&self) -> Option<&Path> {
        self.source.as_deref()
    }

    pub fn readRecord<T>(
        &mut self,
        create: impl FnOnce(DataLine<'_>) -> HtsResult<T>,
    ) -> HtsResult<Option<T>> {
        self.skipCommentLines(|table, fields| {
            if fields.len() != table.columns.len() {
                return Err(table.formatException(&format!(
                    "mismatch between number of values in line ({}) and number of columns ({})",
                    fields.len(), table.columns.len())));
            }
            create(DataLine::new(&table.columns, fields, table.getSource(), Some(table.input.getLineNumber())))
        })
    }

    // readRecord(String) neither consumes the input stream nor updates metadata.
    pub fn readRecordFromLine<T>(
        &self,
        line: &str,
        create: impl FnOnce(DataLine<'_>) -> HtsResult<T>,
    ) -> HtsResult<Option<T>> {
        let fields = parseRow(line, self.columns.len(), || Err(exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            "the single line input is in fact a multi-line entry",
        )))?;
        if self.isCommentLine(&fields) || self.isHeaderLine(&fields) {
            return Ok(None);
        }
        if fields.len() != self.columns.len() {
            return Err(formatException(None, None, "invalid number of columns"));
        }
        create(DataLine::new(&self.columns, &fields, None, None)).map(Some)
    }

    pub fn iterator<'r, T: 'r>(
        &'r mut self,
        mut create: impl FnMut(DataLine<'_>) -> HtsResult<T> + 'r,
    ) -> impl Iterator<Item = HtsResult<T>> + 'r {
        std::iter::from_fn(move || self.readRecord(&mut create).transpose())
    }

    // The upstream spliterator reports unknown size and preserves encounter
    // order. A single cursor owns the remaining input, including comments.
    pub fn spliterator<'r, T: 'r>(
        &'r mut self,
        create: impl FnMut(DataLine<'_>) -> HtsResult<T> + 'r,
    ) -> impl Iterator<Item = HtsResult<T>> + 'r {
        self.iterator(create).fuse()
    }

    pub fn stream<'r, T: 'r>(
        &'r mut self,
        create: impl FnMut(DataLine<'_>) -> HtsResult<T> + 'r,
    ) -> impl Iterator<Item = HtsResult<T>> + 'r {
        self.spliterator(create)
    }

    pub fn toList<T>(&mut self, create: impl FnMut(DataLine<'_>) -> HtsResult<T>) -> HtsResult<Vec<T>> {
        self.stream(create).collect()
    }

    pub fn close(&mut self) {
        self.input.close();
        self.exhausted = true;
    }
}
