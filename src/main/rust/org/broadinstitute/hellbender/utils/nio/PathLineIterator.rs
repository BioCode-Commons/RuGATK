//! Local PathLineIterator. Keep raw lines here. IntervalUtils applies its
//! own trimming and empty-line rules after decoding.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        cram::io::InputStreamUtils,
        util::{BlockCompressedInputStream, BufferedLineReader, IOUtil},
    },
};
use std::{fs::File, io::Read};

pub struct PathLineIterator {
    lines: BufferedLineReader<Box<dyn Read>>,
    finished: bool,
}

impl PathLineIterator {
    pub fn new(source: &HtsPath) -> HtsResult<Self> {
        let path = source.toPath().map_err(user)?;
        let error = || user(format!("Error reading {}", source.getURIString()));
        let mut file = File::open(path).map_err(|_| error())?;
        let input: Box<dyn Read> = if IOUtil::hasBlockCompressedExtensionPath(path) {
            // IOUtils.makeZippedInputStream probes the input before wrapping
            // it. Files.newInputStream for a local file does not support
            // mark/reset, so do not introduce buffering before this call.
            let blocked = BlockCompressedInputStream::isValidFile(
                &mut InputStreamUtils::fromReader(&mut file),
            ).map_err(|cause| {
                if cause.kind() == std::io::ErrorKind::InvalidInput {
                    Failure(3, format!("java.lang.RuntimeException: {cause}"))
                } else {
                    error()
                }
            })?;
            if blocked {
                Box::new(BlockCompressedInputStream::new(file))
            } else {
                IOUtil::openGzipFileForReading(path).map_err(|_| error())?
            }
        } else {
            Box::new(file)
        };
        // Match BufferedReader and InputStreamReader(UTF-8), including CR,
        // CRLF, lone LF, an unterminated last line, and malformed characters.
        let lines = BufferedLineReader::withBufferSize(input, 8192).map_err(|_| error())?;
        Ok(Self { lines, finished: false })
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }

    pub fn close(&mut self) {
        self.finished = true;
        self.lines.close();
    }
}

impl Iterator for PathLineIterator {
    type Item = HtsResult<String>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.finished {
            return None;
        }
        match self.lines.readLine() {
            Ok(Some(line)) => Some(Ok(line)),
            Ok(None) => {
                self.finished = true;
                None
            }
            Err(error) => {
                self.finished = true;
                let text = error.to_string();
                let reason = text.split(" (os error ").next().unwrap_or(&text);
                Some(Err(Failure(3, format!(
                    "java.io.UncheckedIOException: java.io.IOException: {reason}"
                ))))
            }
        }
    }
}
