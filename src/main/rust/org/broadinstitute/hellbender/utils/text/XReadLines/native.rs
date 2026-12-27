//! Local path overload of XReadLines. Look ahead before returning a line
//! to the caller, including the read which detects end of input.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::util::{BlockCompressedInputStream, BufferedLineReader, IOUtil};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{
    fs::File,
    io::{self, Read},
    path::Path,
};

pub struct XReadLines<'a> {
    reader: BufferedLineReader<Box<dyn Read>>,
    trimWhitespace: bool,
    commentPrefix: Option<&'a str>,
    nextLine: Option<String>,
}
impl<'a> XReadLines<'a> {
    /// The outer loader handles failures opening the path. Errors during
    /// XReadLines lookahead are Java IllegalArgumentException instead.
    pub fn new(
        path: &Path,
        trimWhitespace: bool,
        commentPrefix: Option<&'a str>,
        openError: impl FnOnce(String) -> Failure,
    ) -> HtsResult<Self> {
        let open = || -> Result<Box<dyn Read>, String> {
            // IOUtils.makeReaderMaybeGzipped checks only the exact suffix .gz.
            if path.as_os_str().as_encoded_bytes().ends_with(b".gz") {
                if IOUtil::isBlockCompressed(path).map_err(|e| e.to_string())? {
                    return Ok(Box::new(
                        BlockCompressedInputStream::open(path).map_err(|e| e.to_string())?,
                    ));
                }
                IOUtil::openGzipFileForReading(path).map_err(|e| e.to_string())
            } else {
                Ok(Box::new(File::open(path).map_err(|e| match e.kind() {
                    io::ErrorKind::NotFound | io::ErrorKind::PermissionDenied => {
                        path.display().to_string()
                    }
                    _ => e.to_string(),
                })?))
            }
        };
        let mut lines = Self {
            reader: BufferedLineReader::new(open().map_err(openError)?),
            trimWhitespace,
            commentPrefix,
            nextLine: None,
        };
        lines.nextLine = lines.readNextLine()?;
        Ok(lines)
    }
    fn readNextLine(&mut self) -> HtsResult<Option<String>> {
        while let Some(mut line) = self.reader.readLine().map_err(|e| {
            Failure(
                3,
                format!("java.lang.IllegalArgumentException: java.io.IOException: {e}"),
            )
        })? {
            if self.trimWhitespace {
                if line.starts_with(|c: char| c <= ' ') || line.ends_with(|c: char| c <= ' ') {
                    line = JStr::from(line).trim().to_string_lossy();
                }
                if line.is_empty() {
                    continue;
                }
            }
            if self
                .commentPrefix
                .is_some_and(|prefix| line.starts_with(prefix))
            {
                continue;
            }
            return Ok(Some(line));
        }
        Ok(None)
    }
    pub fn hasNext(&self) -> bool {
        self.nextLine.is_some()
    }
    pub fn nextLine(&mut self) -> HtsResult<Option<String>> {
        if self.nextLine.is_none() {
            return Ok(None);
        }
        let next = self.readNextLine()?;
        if next.is_none() {
            self.reader.close();
        }
        Ok(std::mem::replace(&mut self.nextLine, next))
    }
}
impl Iterator for XReadLines<'_> {
    type Item = HtsResult<String>;
    fn next(&mut self) -> Option<Self::Item> {
        self.nextLine().transpose()
    }
}
