//! Local UTF-8 TableWriter using the TSV quoting and backslash escaping rules.
#![allow(non_snake_case)]
use crate::{
    data_line::DataLine,
    failure::{Failure, HtsResult},
    simple_xsv_writer::{encodeUtf8, XSVError, ENCODER_BYTES},
    table_column_collection::TableColumnCollection,
    table_utils::{atFrame, COLUMN_SEPARATOR, COMMENT_PREFIX, ESCAPE_CHARACTER, QUOTE_CHARACTER},
};
use std::{fs::File, io::{self, Write}, path::Path};

pub const METADATA_TAG: &str = "<METADATA>";

pub struct TableWriter<'a, W: Write> {
    writer: W,
    columns: &'a TableColumnCollection<'a>,
    headerWritten: bool,
    lineNumber: i64,
    line: String,
    pending: Option<Vec<u8>>,
    rawClose: Option<fn(&mut W) -> io::Result<()>>,
}

fn ioError(error: io::Error) -> Failure {
    Failure(3, format!("java.io.IOException: {error}"))
}

impl<'a> TableWriter<'a, File> {
    pub fn new(path: &Path, columns: &'a TableColumnCollection<'a>) -> HtsResult<Self> {
        let file = File::create(path)
            .map_err(|e| Failure(3, XSVError::open(path, e).to_string()))?;
        let mut table = Self::fromWriter(file, columns);
        table.pending = Some(Vec::with_capacity(ENCODER_BYTES));
        Ok(table)
    }
}

impl<'a, W: Write> TableWriter<'a, W> {
    pub fn fromWriter(writer: W, columns: &'a TableColumnCollection<'a>) -> Self {
        Self {
            writer,
            columns,
            headerWritten: false,
            lineNumber: 0,
            line: String::new(),
            pending: None,
            rawClose: None,
        }
    }

    /// For writers with a fallible close operation in addition to flush.
    pub fn newWithClose(
        writer: W,
        columns: &'a TableColumnCollection<'a>,
        close: fn(&mut W) -> io::Result<()>,
    ) -> Self {
        let mut table = Self::fromWriter(writer, columns);
        table.rawClose = Some(close);
        table
    }

    fn writeNext(&mut self, fields: &[&str]) -> HtsResult<()> {
        let line = &mut self.line;
        line.clear();
        for (i, field) in fields.iter().enumerate() {
            if i > 0 {
                line.push(COLUMN_SEPARATOR);
            }
            if field.contains([COLUMN_SEPARATOR, QUOTE_CHARACTER, ESCAPE_CHARACTER, '\r', '\n']) {
                line.push(QUOTE_CHARACTER);
                let mut start = 0;
                for (index, _) in field.match_indices([QUOTE_CHARACTER, ESCAPE_CHARACTER]) {
                    line.push_str(&field[start..index]);
                    line.push(ESCAPE_CHARACTER);
                    start = index;
                }
                line.push_str(&field[start..]);
                line.push(QUOTE_CHARACTER);
            } else {
                line.push_str(field);
            }
        }
        line.push('\n');
        match self.pending.as_mut() {
            Some(pending) => encodeUtf8(&mut self.writer, pending, line),
            None => self.writer.write_all(line.as_bytes()),
        }.map_err(ioError)?;
        self.lineNumber = self.lineNumber.wrapping_add(1);
        Ok(())
    }

    pub fn writeComment(&mut self, comment: &str) -> HtsResult<()> {
        self.writeNext(&[&format!("{COMMENT_PREFIX}{comment}")])
    }

    pub fn writeMetadata(&mut self, key: &str, value: &str) -> HtsResult<()> {
        if self.headerWritten {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Metadata must precede the header.".into()));
        }
        self.writeComment(&format!("{METADATA_TAG}{key}={value}"))
    }

    pub fn writeHeaderIfApplies(&mut self) -> HtsResult<()> {
        if !self.headerWritten {
            let columns = self.columns;
            self.writeNext(columns.names())?;
            self.headerWritten = true;
        }
        Ok(())
    }

    pub fn writeRecord(
        &mut self,
        composeLine: impl FnOnce(&mut DataLine<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.writeHeaderIfApplies()?;
        let mut line = DataLine::new(self.lineNumber.wrapping_add(1), self.columns);
        composeLine(&mut line)?;
        let fields = line.unpack().map_err(|e| {
            let error = atFrame(e, "DataLine", "unpack", 150);
            atFrame(error, "TableWriter", "writeRecord", 203)
        })?;
        self.writeNext(&fields)
    }

    pub fn writeAllRecords<R>(
        &mut self,
        records: impl IntoIterator<Item = R>,
        mut composeLine: impl FnMut(R, &mut DataLine<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        for record in records {
            self.writeRecord(|line| composeLine(record, line))?;
        }
        Ok(())
    }

    pub fn flush(&mut self) -> HtsResult<()> {
        self.writeHeaderIfApplies()?;
        if let Some(pending) = self.pending.as_mut() {
            self.writer.write_all(pending).map_err(ioError)?;
            pending.clear();
        }
        self.writer.flush().map_err(ioError)
    }

    pub fn close(mut self) -> HtsResult<()> {
        self.flush()?;
        if let Some(close) = self.rawClose {
            // OpenCSV closes PrintWriter and then its underlying Writer.
            // Keep both operations observable to the supplied adapter.
            let first = close(&mut self.writer);
            let second = close(&mut self.writer);
            first.and(second).map_err(ioError)?;
        }
        Ok(())
    }
}
