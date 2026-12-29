//! Rust port of GATK 4.7.0.0 SimpleXSVWriter.java and its OpenCSV 3.4
//! default quoting rules for local UTF-8 files and supplied output streams.
#![allow(non_snake_case)]

use std::{
    cell::{Cell, RefCell},
    collections::{hash_map::Entry, HashMap},
    fmt,
    fs::File,
    io::{self, Write},
    path::Path,
    rc::Rc,
};

#[derive(Debug, Eq, PartialEq)]
pub struct XSVError {
    pub class: &'static str,
    pub message: String,
}

impl XSVError {
    fn new(class: &'static str, message: impl Into<String>) -> Self {
        Self {
            class,
            message: message.into(),
        }
    }

    fn gatk(message: impl Into<String>) -> Self {
        Self::new(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            message,
        )
    }

    fn state(message: impl Into<String>) -> Self {
        Self::new("java.lang.IllegalStateException", message)
    }

    fn argument(message: impl Into<String>) -> Self {
        Self::new("java.lang.IllegalArgumentException", message)
    }

    pub(crate) fn open(path: &Path, error: io::Error) -> Self {
        let path = path.display().to_string();
        match error.kind() {
            io::ErrorKind::NotFound => Self::new("java.nio.file.NoSuchFileException", path),
            io::ErrorKind::PermissionDenied => {
                Self::new("java.nio.file.AccessDeniedException", path)
            }
            _ => {
                let text = error.to_string();
                let reason = text.split(" (os error ").next().unwrap_or(&text);
                Self::new(
                    "java.nio.file.FileSystemException",
                    format!("{path}: {reason}"),
                )
            }
        }
    }
}

impl fmt::Display for XSVError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.class, self.message)
    }
}

impl std::error::Error for XSVError {}

struct Header {
    expectedNumColumns: usize,
    headerMap: HashMap<String, i32>,
}

struct Row {
    lineToBuild: RefCell<Vec<Option<Rc<str>>>>,
    hasBuilt: Cell<bool>,
}

pub struct SimpleXSVWriter<W: Write> {
    header: RefCell<Option<Header>>,
    outputWriter: RefCell<Output<W>>,
    currentLineBuilder: RefCell<Option<Rc<Row>>>,
}

impl SimpleXSVWriter<File> {
    /// Files.newOutputStream opens and truncates the file before the
    /// delegated constructor validates the separator.
    pub fn fromPath(path: impl AsRef<Path>, separator: char) -> Result<Self, XSVError> {
        let path = path.as_ref();
        let file = File::create(path).map_err(|e| XSVError::open(path, e))?;
        let mut writer = Self::new(file, separator)?;
        writer.outputWriter.get_mut().pending = Some(Vec::with_capacity(ENCODER_BYTES));
        Ok(writer)
    }
}

impl<W: Write> SimpleXSVWriter<W> {
    pub fn new(writer: W, separator: char) -> Result<Self, XSVError> {
        if separator == '\n' {
            return Err(XSVError::state(
                "Column separator cannot be a newline character",
            ));
        }
        Ok(Self {
            header: RefCell::new(None),
            outputWriter: RefCell::new(Output {
                writer: Some(writer),
                separator,
                line: String::new(),
                pending: None,
                rawClose: None,
                closed: false,
            }),
            currentLineBuilder: RefCell::new(None),
        })
    }

    /// Supply the close operation for a Java-style Writer with observable
    /// close failures. The Rust Write trait itself only exposes flush.
    pub fn newWithClose(
        writer: W,
        separator: char,
        close: fn(&mut W) -> io::Result<()>,
    ) -> Result<Self, XSVError> {
        let mut result = Self::new(writer, separator)?;
        result.outputWriter.get_mut().rawClose = Some(close);
        Ok(result)
    }

    pub fn setHeaderLine(&self, columns: &[Option<&str>]) -> Result<(), XSVError> {
        let mut header = self.header.borrow_mut();
        if header.is_some() {
            return Err(XSVError::gatk("Cannot modify header line once set"));
        }
        // Java writes the header before validating it. On failure the
        // partial column index and the full expected width remain in use.
        self.outputWriter
            .borrow_mut()
            .writeNext(columns.iter().copied());
        let header = header.insert(Header {
            expectedNumColumns: columns.len(),
            headerMap: HashMap::with_capacity(columns.len()),
        });
        for (i, &name) in columns.iter().enumerate() {
            let name = name.ok_or_else(|| {
                XSVError::argument(format!("Provided header had null column at position: {i}"))
            })?;
            match header.headerMap.entry(name.to_owned()) {
                Entry::Vacant(slot) => {
                    slot.insert(i as i32);
                }
                Entry::Occupied(_) => {
                    return Err(XSVError::gatk(format!(
                        "Column names must be unique, but found a duplicate name: {name}"
                    )));
                }
            }
        }
        Ok(())
    }

    pub fn getIndexForColumn<'a>(
        &self,
        column: impl Into<Option<&'a str>>,
    ) -> Result<i32, XSVError> {
        let header = self.header.borrow();
        let header = header.as_ref().ok_or_else(|| {
            XSVError::argument("Cannot request column index if the header has not been specified")
        })?;
        let column = column.into();
        column
            .and_then(|s| header.headerMap.get(s).copied())
            .ok_or_else(|| {
                XSVError::argument(format!(
                    "Requested column {} does not exist in the provided header",
                    column.unwrap_or("null")
                ))
            })
    }

    fn writePending(&self) -> Result<(), XSVError> {
        let pending = self.currentLineBuilder.borrow().clone();
        if let Some(row) = pending {
            LineBuilder { writer: self, row }.write()?;
        }
        Ok(())
    }

    pub fn getNewLineBuilder(&self) -> Result<LineBuilder<'_, W>, XSVError> {
        let width = self
            .header
            .borrow()
            .as_ref()
            .ok_or_else(|| {
                XSVError::gatk("Cannot construct line without first setting the header line")
            })?
            .expectedNumColumns;
        self.writePending()?;
        let row = Rc::new(Row {
            lineToBuild: RefCell::new(vec![None; width]),
            hasBuilt: Cell::new(false),
        });
        *self.currentLineBuilder.borrow_mut() = Some(Rc::clone(&row));
        Ok(LineBuilder { writer: self, row })
    }

    fn writeLine(&self, line: &[Option<Rc<str>>]) {
        self.outputWriter
            .borrow_mut()
            .writeNext(line.iter().map(Option::as_deref));
        self.currentLineBuilder.borrow_mut().take();
    }

    pub fn close(&self) -> Result<(), XSVError> {
        self.writePending()?;
        self.outputWriter.borrow_mut().close()
    }
}

pub enum Column<'a> {
    Index(i32),
    Heading(Option<&'a str>),
}

impl From<i32> for Column<'_> {
    fn from(index: i32) -> Self {
        Self::Index(index)
    }
}

impl<'a> From<&'a str> for Column<'a> {
    fn from(heading: &'a str) -> Self {
        Self::Heading(Some(heading))
    }
}

impl<'a> From<Option<&'a str>> for Column<'a> {
    fn from(heading: Option<&'a str>) -> Self {
        Self::Heading(heading)
    }
}

pub struct LineBuilder<'a, W: Write> {
    writer: &'a SimpleXSVWriter<W>,
    row: Rc<Row>,
}

impl<W: Write> LineBuilder<'_, W> {
    /// Both the Java array and list overloads copy the cells in order.
    pub fn setRow(&self, row: &[Option<&str>]) -> Result<&Self, XSVError> {
        self.checkAlterationAfterWrite()?;
        let mut line = self.row.lineToBuild.borrow_mut();
        if row.len() != line.len() {
            return Err(XSVError::state(
                "Provided line must have the correct number of columns",
            ));
        }
        for (cell, &value) in line.iter_mut().zip(row) {
            *cell = value.map(Rc::from);
        }
        Ok(self)
    }

    pub fn setColumn<'a>(
        &self,
        column: impl Into<Column<'a>>,
        value: Option<&str>,
    ) -> Result<&Self, XSVError> {
        // The String overload resolves the name before the int overload
        // checks whether the line was already written.
        let index = match column.into() {
            Column::Index(i) => i,
            Column::Heading(name) => self.writer.getIndexForColumn(name)?,
        };
        self.checkAlterationAfterWrite()?;
        let mut line = self.row.lineToBuild.borrow_mut();
        let length = line.len();
        let cell = line.get_mut(index as usize).ok_or_else(|| {
            XSVError::new(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {length}"),
            )
        })?;
        *cell = value.map(Rc::from);
        Ok(self)
    }

    pub fn fill(&self, filling: Option<&str>) -> Result<&Self, XSVError> {
        self.checkAlterationAfterWrite()?;
        if let Some(filling) = filling {
            let mut shared = None;
            for cell in self.row.lineToBuild.borrow_mut().iter_mut() {
                if cell.is_none() {
                    *cell = Some(Rc::clone(shared.get_or_insert_with(|| Rc::from(filling))));
                }
            }
        }
        Ok(self)
    }

    pub fn write(&self) -> Result<(), XSVError> {
        let line = self.row.lineToBuild.borrow();
        if line.iter().any(Option::is_none) {
            let cells: Vec<_> = line
                .iter()
                .map(|v| v.as_deref().unwrap_or("null"))
                .collect();
            return Err(XSVError::state(format!(
                "Attempted to construct an incomplete line, make sure all columns are filled: [{}]",
                cells.join(", ")
            )));
        }
        // Repeated writes are allowed. Only mutators check hasBuilt.
        self.writer.writeLine(&line);
        self.row.hasBuilt.set(true);
        Ok(())
    }

    fn checkAlterationAfterWrite(&self) -> Result<(), XSVError> {
        if self.row.hasBuilt.get() {
            return Err(XSVError::state(
                "Cannot make alterations to an already written out CSV line",
            ));
        }
        Ok(())
    }
}

pub(crate) const ENCODER_BYTES: usize = 8192;

struct Output<W> {
    writer: Option<W>,
    separator: char,
    line: String,
    pending: Option<Vec<u8>>,
    rawClose: Option<fn(&mut W) -> io::Result<()>>,
    closed: bool,
}

impl<W: Write> Output<W> {
    fn writeNext<'a>(&mut self, fields: impl Iterator<Item = Option<&'a str>>) {
        if self.closed {
            return;
        }
        self.line.clear();
        for (i, field) in fields.enumerate() {
            if i != 0 {
                self.line.push(self.separator);
            }
            let Some(value) = field else { continue };
            if value.contains(self.separator) || value.contains(['"', '\r', '\n']) {
                self.line.push('"');
                for piece in value.split_inclusive('"') {
                    self.line.push_str(piece);
                    if piece.ends_with('"') {
                        self.line.push('"');
                    }
                }
                self.line.push('"');
            } else {
                self.line.push_str(value);
            }
        }
        self.line.push('\n');
        let Some(writer) = self.writer.as_mut() else {
            return;
        };
        // OpenCSV writes through PrintWriter, which records I/O errors
        // internally. SimpleXSVWriter never calls checkError.
        if let Some(pending) = self.pending.as_mut() {
            let _ = encodeUtf8(writer, pending, &self.line);
        } else {
            let _ = writer.write_all(self.line.as_bytes());
        }
    }

    fn close(&mut self) -> Result<(), XSVError> {
        let Some(writer) = self.writer.as_mut() else {
            return Ok(());
        };
        if !self.closed {
            if let Some(bytes) = self.pending.take() {
                let _ = writer.write_all(&bytes);
            }
            let _ = writer.flush();
            if let Some(close) = self.rawClose {
                let _ = close(writer);
            }
            self.closed = true;
        }
        // After closing PrintWriter, OpenCSV explicitly closes the raw
        // Writer a second time. Only that close can propagate an IOException.
        if let Some(close) = self.rawClose {
            close(writer).map_err(|e| XSVError::new("java.io.IOException", e.to_string()))?;
        } else {
            self.writer.take();
        }
        Ok(())
    }
}

// OutputStreamWriter keeps a partial UTF-8 buffer until flush or close. On a
// failed traversal, dropping the writer must not flush that buffer.
pub(crate) fn encodeUtf8<W: Write>(
    writer: &mut W,
    pending: &mut Vec<u8>,
    mut text: &str,
) -> io::Result<()> {
    while !text.is_empty() {
        let mut n = (ENCODER_BYTES - pending.len()).min(text.len());
        while !text.is_char_boundary(n) {
            n -= 1;
        }
        pending.extend_from_slice(&text.as_bytes()[..n]);
        text = &text[n..];
        if !text.is_empty() {
            writer.write_all(pending)?;
            pending.clear();
        }
    }
    Ok(())
}
