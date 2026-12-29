//! Path and reader overloads of XReadLines. Look ahead before handing out
//! the pending line, including the read which detects end of input.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::{
    cram::io::CRAMByteReader,
    util::{
        BlockCompressedInputStream, BlockCompressedStreamConstants, BufferedLineReader,
        RuntimeIOException,
    },
    FileTruncatedException, SAMFormatException,
};
use rupicard_jdk::java::io::file as javaFile;
use rupicard_zlib::gzip_input::GzipReader;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, Cursor, ErrorKind, Read},
    path::Path,
};

const BUFFER_SIZE: usize = 8192;
const HEADER_LENGTH: usize = BlockCompressedStreamConstants::BLOCK_HEADER_LENGTH;

struct Bgzf(BlockCompressedInputStream<'static>);
impl Read for Bgzf {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        // The Java byte-array overload reports a failed following block
        // immediately, even when part of this request has been copied.
        self.0.readBuffer(output).map(|n| n.max(0) as usize)
    }
}

struct Gzip<R>(GzipReader<R>);
impl<R: Read> Read for Gzip<R> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let mut used = 0;
        while used < output.len() {
            let n = self.0.read(&mut output[used..])?;
            used += n;
            // StreamDecoder checks available() before asking the inflater
            // for more. The trailer check can wait until the next read.
            if n == 0 || !self.0.available() {
                break;
            }
        }
        Ok(used)
    }
}

#[derive(Clone, Copy)]
enum InputKind {
    Plain,
    Gzip,
    Bgzf,
}
type Input = (Box<dyn Read>, InputKind);

// The path constructor exposes the checked exception. Existing tool
// loaders supply their own diagnostic using only its nullable message.
struct OpenError {
    class: &'static str,
    message: Option<String>,
}

fn ioMessage(error: &io::Error) -> String {
    let message = error.to_string();
    if error.raw_os_error().is_some() {
        if let Some((reason, _)) = message.rsplit_once(" (os error ") {
            return reason.to_owned();
        }
    }
    message
}

fn streamError(error: io::Error) -> OpenError {
    let class = match error.kind() {
        ErrorKind::InvalidData => "java.util.zip.ZipException",
        ErrorKind::UnexpectedEof => "java.io.EOFException",
        _ => "java.io.IOException",
    };
    let message = if error.kind() == ErrorKind::UnexpectedEof && error.get_ref().is_none() {
        None
    } else {
        Some(ioMessage(&error))
    };
    OpenError { class, message }
}

fn makeZippedInputStream(input: impl Read + 'static, bgzf: bool) -> io::Result<Input> {
    if bgzf {
        let stream = BlockCompressedInputStream::withBuffering(input, false);
        Ok((Box::new(Bgzf(stream)), InputKind::Bgzf))
    } else {
        // GZIPInputStream(InputStream) uses a 512-byte inflater buffer.
        // The first gzip header is checked during construction.
        Ok((Box::new(Gzip(GzipReader::new(input, 512)?)), InputKind::Gzip))
    }
}

fn makeReaderMaybeGzipped(path: &Path) -> Result<Input, OpenError> {
    let normalized = path
        .to_str()
        .filter(|s| s.ends_with('/') || s.contains("//"))
        .map(javaFile::file_name);
    let path = normalized.as_deref().map(Path::new).unwrap_or(path);
    // An empty UnixPath uses "." for system calls only.
    let target = if path.as_os_str().is_empty() { Path::new(".") } else { path };
    let file = File::open(target).map_err(|e| {
        let (class, message) = match e.kind() {
            ErrorKind::NotFound => ("java.nio.file.NoSuchFileException", path.display().to_string()),
            ErrorKind::PermissionDenied => ("java.nio.file.AccessDeniedException", path.display().to_string()),
            _ => ("java.nio.file.FileSystemException", format!("{}: {}", path.display(), ioMessage(&e))),
        };
        OpenError { class, message: Some(message) }
    })?;
    // IOUtils checks the exact suffix, independent of file contents.
    if !path.as_os_str().as_encoded_bytes().ends_with(b".gz") {
        return Ok((Box::new(file), InputKind::Plain));
    }
    let mut source = BufReader::with_capacity(BUFFER_SIZE, file);
    let header = source.fill_buf().map_err(streamError)?;
    let probe = |s: &[u8]| {
        BlockCompressedInputStream::isValidFile(&mut CRAMByteReader::new(s)).map_err(streamError)
    };
    if header.len() >= HEADER_LENGTH {
        let bgzf = probe(&header[..HEADER_LENGTH])?;
        makeZippedInputStream(source, bgzf).map_err(streamError)
    } else {
        // A short initial read does not imply EOF. Replay just the bytes
        // consumed by the probe, including on a non-seekable descriptor.
        let mut prefix = Vec::with_capacity(HEADER_LENGTH);
        source
            .by_ref()
            .take(HEADER_LENGTH as u64)
            .read_to_end(&mut prefix)
            .map_err(streamError)?;
        let bgzf = probe(&prefix)?;
        makeZippedInputStream(Cursor::new(prefix).chain(source), bgzf).map_err(streamError)
    }
}

fn readError(kind: InputKind, error: io::Error) -> Failure {
    // XReadLines wraps checked IOExceptions only. HTSJDK runtime exceptions
    // propagate with the original class and message.
    if let Some(cause) = error.get_ref() {
        if let Some(e) = cause.downcast_ref::<FileTruncatedException>() {
            return Failure(3, e.toString());
        }
        if let Some(e) = cause.downcast_ref::<SAMFormatException>() {
            return Failure(3, e.toString());
        }
        if let Some(e) = cause.downcast_ref::<RuntimeIOException>() {
            return Failure(3, e.toString());
        }
    }
    let cause = if matches!(kind, InputKind::Gzip) {
        let OpenError { class, message } = streamError(error);
        match message {
            Some(m) => format!("{class}: {m}"),
            None => class.to_owned(),
        }
    } else {
        let message = ioMessage(&error);
        if matches!(kind, InputKind::Bgzf) && message.starts_with("java.lang.") {
            return Failure(3, message);
        }
        format!("java.io.IOException: {message}")
    };
    Failure(3, format!("java.lang.IllegalArgumentException: {cause}"))
}

pub struct XReadLines<'a> {
    reader: BufferedLineReader<Box<dyn Read + 'a>>,
    kind: InputKind,
    trimWhitespace: bool,
    commentPrefix: Option<&'a str>,
    nextLine: Option<String>,
}

impl<'a> XReadLines<'a> {
    pub fn fromPath(path: &Path) -> HtsResult<Self> {
        Self::fromPathWithOptions(path, true, None)
    }

    pub fn fromPathWithOptions(
        path: &Path,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
    ) -> HtsResult<Self> {
        let (input, kind) = makeReaderMaybeGzipped(path).map_err(|e| {
            Failure(3, match e.message {
                Some(message) => format!("{}: {message}", e.class),
                None => e.class.to_owned(),
            })
        })?;
        Self::buffer(input, kind, trimWhitespace, commentPrefix)
    }

    /// The outer loader handles failures opening the path. Lookahead
    /// begins after opening, including the very first read.
    pub fn new(
        path: &Path,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
        openError: impl FnOnce(String) -> Failure,
    ) -> HtsResult<Self> {
        let (input, kind) = makeReaderMaybeGzipped(path)
            .map_err(|e| openError(e.message.unwrap_or_else(|| "null".to_owned())))?;
        Self::buffer(input, kind, trimWhitespace, commentPrefix)
    }

    pub fn fromReader(
        input: impl Read + 'a,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
    ) -> HtsResult<Self> {
        Self::buffer(Box::new(input), InputKind::Plain, trimWhitespace, commentPrefix)
    }

    fn buffer(
        input: Box<dyn Read + 'a>,
        kind: InputKind,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
    ) -> HtsResult<Self> {
        let reader = BufferedLineReader::withBufferSize(input, BUFFER_SIZE as i32)
            .map_err(|e| readError(kind, e))?;
        Self::lookAhead(reader, kind, trimWhitespace, commentPrefix)
    }

    pub fn fromBufferedReader(
        reader: BufferedLineReader<Box<dyn Read + 'a>>,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
    ) -> HtsResult<Self> {
        Self::lookAhead(reader, InputKind::Plain, trimWhitespace, commentPrefix)
    }

    fn lookAhead(
        reader: BufferedLineReader<Box<dyn Read + 'a>>,
        kind: InputKind,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
    ) -> HtsResult<Self> {
        let mut lines = Self { reader, kind, trimWhitespace, commentPrefix, nextLine: None };
        lines.nextLine = lines.readNextLine()?;
        Ok(lines)
    }

    fn readNextLine(&mut self) -> HtsResult<Option<String>> {
        while let Some(mut line) = self.reader.readLine().map_err(|e| readError(self.kind, e))? {
            if self.trimWhitespace {
                // String.trim removes U+0000..U+0020 before checking the prefix.
                let end = line.trim_end_matches(|c: char| c <= ' ').len();
                if end == 0 {
                    continue;
                }
                line.truncate(end);
                let start = line.len() - line.trim_start_matches(|c: char| c <= ' ').len();
                if start != 0 {
                    line.replace_range(..start, "");
                }
            }
            if self.commentPrefix.is_some_and(|prefix| line.starts_with(prefix)) {
                continue;
            }
            return Ok(Some(line));
        }
        Ok(None)
    }

    pub fn hasNext(&self) -> bool {
        self.nextLine.is_some()
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }

    pub fn readLines(&mut self) -> HtsResult<Vec<String>> {
        self.by_ref().collect()
    }

    /// A direct next() attempts another read even if hasNext() is false.
    /// On an initially empty stream this returns null and closes the reader.
    pub fn nextLine(&mut self) -> HtsResult<Option<String>> {
        let next = self.readNextLine()?;
        if next.is_none() {
            self.close();
        }
        Ok(std::mem::replace(&mut self.nextLine, next))
    }

    pub fn remove(&mut self) -> HtsResult<()> {
        Err(Failure(3, "java.lang.UnsupportedOperationException".into()))
    }

    pub fn close(&mut self) {
        // Retain the pending line after an explicit early close.
        self.reader.close();
    }
}

impl Iterator for XReadLines<'_> {
    type Item = HtsResult<String>;
    fn next(&mut self) -> Option<Self::Item> {
        if !self.hasNext() {
            return None;
        }
        self.nextLine().transpose()
    }
}
