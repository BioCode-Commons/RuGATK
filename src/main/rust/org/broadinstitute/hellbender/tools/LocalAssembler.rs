//! Human structural variant assembly over local genomic intervals.
#[path = "LocalAssembler/identity.rs"]
mod identity;
#[path = "LocalAssembler/assembly.rs"]
mod assembly;
#[path = "LocalAssembler/paths.rs"]
mod paths;
#[path = "LocalAssembler/reads.rs"]
mod reads;
#[path = "LocalAssembler/cli.rs"]
mod cli;
pub(crate) use cli::{run_os, validate_args};

struct Read {
    bases: Vec<u8>,
    quals: Vec<u8>,
}

use crate::{failure::Failure, gatk_path::GATKPath, user_exception::UserException};
use rupicard_jdk::java::lang::j_str::JStr;
use rupicard_zlib::gzip::GzipWriter;
use std::io::{self, BufWriter, Write};

type Stream = Box<dyn Write + Send>;

enum Output {
    Plain(Stream),
    Gzip(GzipWriter<Stream>),
}

impl Write for Output {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(out) => out.write(bytes),
            Self::Gzip(out) => out.write(bytes),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(out) => out.flush(),
            Self::Gzip(out) => out.flush(),
        }
    }
}

/// A UTF-8 text stream over the provider's output. An incomplete UTF-16
/// pair can span calls, including an intervening flush.
#[must_use = "call close to report errors while finishing the stream"]
pub struct BufferedWriter {
    output: BufWriter<Output>,
    pending_high: Option<u16>,
    closed: bool,
}

impl BufferedWriter {
    pub fn write(&mut self, text: &JStr) -> io::Result<()> {
        self.write_utf16(text.as_units())
    }

    pub fn write_utf16(&mut self, units: &[u16]) -> io::Result<()> {
        let Some((&last, rest)) = units.split_last() else {
            return Ok(());
        };
        let pending = self.pending_high.take();
        let (complete, next_pending) = if (0xd800..=0xdbff).contains(&last) {
            (rest, Some(last))
        } else {
            (units, None)
        };
        // OutputStreamWriter's UTF-8 encoder uses a single '?' byte for
        // malformed input. U+FFFD in the original string remains U+FFFD.
        let mut bytes = [0u8; 4];
        for scalar in char::decode_utf16(pending.into_iter().chain(complete.iter().copied())) {
            let encoded = scalar.unwrap_or('?').encode_utf8(&mut bytes);
            self.output.write_all(encoded.as_bytes())?;
        }
        // On failure, close must not emit a replacement for an unaccepted tail.
        self.pending_high = next_pending;
        Ok(())
    }

    /// Rust strings already contain valid UTF-8 and cannot start with a low surrogate.
    pub fn write_str(&mut self, text: &str) -> io::Result<()> {
        if !text.is_empty() {
            self.finish_pending()?;
            self.output.write_all(text.as_bytes())?;
        }
        Ok(())
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.output.flush()
    }

    fn finish_pending(&mut self) -> io::Result<()> {
        if self.pending_high.take().is_some() {
            self.output.write_all(b"?")?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        self.closed = true;
        self.finish_pending()?;
        self.output.flush()?;
        if let Output::Gzip(out) = self.output.get_mut() {
            out.finish()?;
        }
        Ok(())
    }

    /// End the text encoding and report any write or gzip trailer failure.
    pub fn close(mut self) -> io::Result<()> {
        self.finish()
    }
}

impl Drop for BufferedWriter {
    fn drop(&mut self) {
        if !self.closed {
            let _ = self.finish();
        }
    }
}

/// Open the output through its provider. Only a literal `.gz` or `.GZ`
/// suffix on the original path selects gzip.
#[allow(non_snake_case)]
pub fn createBufferedWriter(path: &GATKPath<'_>) -> Result<BufferedWriter, Failure> {
    let stream = path.getOutputStream()?;
    let raw = path.getRawInputString();
    let output = if raw.ends_with(".gz") || raw.ends_with(".GZ") {
        let gzip = GzipWriter::new(stream, -1)
            .map_err(|error| UserException::CouldNotCreateOutputFile(raw, error))?;
        Output::Gzip(gzip)
    } else {
        Output::Plain(stream)
    };
    Ok(BufferedWriter {
        output: BufWriter::new(output),
        pending_high: None,
        closed: false,
    })
}

#[path = "LocalAssembler/graph.rs"]
mod graph;
pub use graph::*;
