//! Path-backed XReadLines. Read the next accepted line before handing out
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
        // HTSJDK's byte-array overload fills the requested range across
        // block boundaries. Its Rust Read implementation stops after one.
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
            // for more. At the end of a member the trailer check can wait.
            if n == 0 || !self.0.available() { break; }
        }
        Ok(used)
    }
}

#[derive(Clone, Copy)]
enum InputKind { Plain, Gzip, Bgzf }
type Input = (Box<dyn Read>, InputKind);

fn makeZippedInputStream(input: impl Read + 'static, bgzf: bool) -> io::Result<Input> {
    if bgzf {
        let stream = BlockCompressedInputStream::withBuffering(input, false);
        Ok((Box::new(Bgzf(stream)), InputKind::Bgzf))
    } else {
        // java.util.zip.GZIPInputStream(InputStream) uses a 512-byte
        // inflater buffer. Header exceptions belong to the open phase.
        Ok((Box::new(Gzip(GzipReader::new(input, 512)?)), InputKind::Gzip))
    }
}

fn makeReaderMaybeGzipped(path: &Path) -> Result<Input, String> {
    // UnixPath uses "." for system calls on the empty path. Keep the
    // supplied spelling for diagnostics and suffix detection.
    let target = if path.as_os_str().is_empty() { Path::new(".") } else { path };
    let file = File::open(target).map_err(|e| match e.kind() {
        ErrorKind::NotFound | ErrorKind::PermissionDenied => path.display().to_string(),
        _ => format!("{}: {}", path.display(), ioMessage(&e)),
    })?;
    // IOUtils uses the exact case-sensitive suffix, independent of magic.
    if !path.as_os_str().as_encoded_bytes().ends_with(b".gz") {
        return Ok((Box::new(file), InputKind::Plain));
    }
    let mut source = BufReader::with_capacity(BUFFER_SIZE, file);
    let header = source.fill_buf().map_err(|e| ioMessage(&e))?;
    let probe = |s: &[u8]| {
        BlockCompressedInputStream::isValidFile(&mut CRAMByteReader::new(s))
            .map_err(|e| ioMessage(&e))
    };
    let stream = if header.len() >= HEADER_LENGTH {
        let bgzf = probe(&header[..HEADER_LENGTH])?;
        makeZippedInputStream(source, bgzf)
    } else {
        // The first read may be short. Replay the probe bytes in order
        // on the same descriptor, even when the input is not seekable.
        let mut prefix = Vec::with_capacity(HEADER_LENGTH);
        source.by_ref().take(HEADER_LENGTH as u64)
            .read_to_end(&mut prefix).map_err(|e| ioMessage(&e))?;
        let bgzf = probe(&prefix)?;
        makeZippedInputStream(Cursor::new(prefix).chain(source), bgzf)
    };
    stream.map_err(|e| match e.kind() {
        ErrorKind::UnexpectedEof if e.get_ref().is_none() => "null".into(),
        _ => ioMessage(&e),
    })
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

fn readError(kind: InputKind, error: io::Error) -> Failure {
    // XReadLines catches checked IOExceptions only. HTSJDK runtime
    // exceptions propagate with the original class and message.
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
    let message = ioMessage(&error);
    let cause = match (kind, error.kind()) {
        (InputKind::Gzip, ErrorKind::InvalidData) => format!("java.util.zip.ZipException: {message}"),
        (InputKind::Gzip, ErrorKind::UnexpectedEof) if error.get_ref().is_none() => {
            "java.io.EOFException".to_owned()
        }
        (InputKind::Gzip, ErrorKind::UnexpectedEof) => format!("java.io.EOFException: {message}"),
        (InputKind::Bgzf, _) if message.starts_with("java.lang.") => return Failure(3, message),
        _ => format!("java.io.IOException: {message}"),
    };
    Failure(3, format!("java.lang.IllegalArgumentException: {cause}"))
}

pub struct XReadLines<'a> {
    reader: BufferedLineReader<Box<dyn Read>>,
    kind: InputKind,
    trimWhitespace: bool,
    commentPrefix: Option<&'a str>,
    nextLine: Option<String>,
}
impl<'a> XReadLines<'a> {
    /// The outer loader handles failures opening the path. Lookahead
    /// begins after opening, including the very first read.
    pub fn new(
        path: &Path,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
        openError: impl FnOnce(String) -> Failure,
    ) -> HtsResult<Self> {
        let normalized = path.to_str()
            .filter(|s| s.ends_with('/') || s.contains("//"))
            .map(javaFile::file_name);
        let path = normalized.as_deref().map(Path::new).unwrap_or(path);
        let (input, kind) = makeReaderMaybeGzipped(path).map_err(openError)?;
        let reader = BufferedLineReader::withBufferSize(input, BUFFER_SIZE as i32)
            .map_err(|e| readError(kind, e))?;
        let mut lines = Self { reader, kind, trimWhitespace, commentPrefix, nextLine: None };
        lines.nextLine = lines.readNextLine()?;
        Ok(lines)
    }

    fn readNextLine(&mut self) -> HtsResult<Option<String>> {
        while let Some(mut line) = self.reader.readLine().map_err(|e| readError(self.kind, e))? {
            if self.trimWhitespace {
                // String.trim removes only U+0000..U+0020. Trim the same
                // allocation before testing the optional comment prefix.
                let end = line.trim_end_matches(|c: char| c <= ' ').len();
                if end == 0 { continue; }
                line.truncate(end);
                let start = line.len() - line.trim_start_matches(|c: char| c <= ' ').len();
                if start != 0 { line.replace_range(..start, ""); }
            }
            if self.commentPrefix.is_some_and(|prefix| line.starts_with(prefix)) {
                continue;
            }
            return Ok(Some(line));
        }
        Ok(None)
    }

    pub fn readLines(&mut self) -> HtsResult<Vec<String>> {
        self.by_ref().collect()
    }

    pub fn hasNext(&self) -> bool {
        self.nextLine.is_some()
    }

    pub fn nextLine(&mut self) -> HtsResult<Option<String>> {
        if self.nextLine.is_none() {
            self.close();
            return Ok(None);
        }
        let next = self.readNextLine()?;
        if next.is_none() {
            self.close();
        }
        Ok(std::mem::replace(&mut self.nextLine, next))
    }

    pub fn close(&mut self) {
        self.reader.close();
    }
}

impl Iterator for XReadLines<'_> {
    type Item = HtsResult<String>;
    fn next(&mut self) -> Option<Self::Item> {
        self.nextLine().transpose()
    }
}
