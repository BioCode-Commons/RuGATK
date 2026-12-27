//! In-memory snapshot of the bytes currently available on a streaming input.
#![allow(non_snake_case)]

use crate::{
    captured_stream_output::{OutputCapture, STREAM_BLOCK_TRANSFER_SIZE},
    failure::{Failure, HtsResult},
    output_stream_settings::OutputStreamSettings,
    stream_location::StreamLocation,
    stream_output::StreamOutput,
};
use std::{borrow::Cow, io};

/// The two InputStream operations used by read(). A read may block, but
/// available() must report how much can be read without blocking.
pub trait SnapshotInput {
    /// None represents Java's -1 at EOF. Some(0) is a zero-byte read.
    fn read(&mut self, buf: &mut [u8]) -> io::Result<Option<usize>>;
    fn available(&mut self) -> io::Result<usize>;
}

#[derive(Debug)]
pub struct CapturedStreamOutputSnapshot {
    bufferStream: Vec<u8>,
}

impl CapturedStreamOutputSnapshot {
    pub fn new(settings: &OutputStreamSettings) -> HtsResult<Self> {
        let locations = settings.getStreamLocations();
        if locations.contains(&StreamLocation::File) {
            // Java's superclass opens the file before checking either
            // forbidden destination. An open failure takes precedence.
            let _ = OutputCapture::new(settings)?;
        }
        if locations.contains(&StreamLocation::Standard) {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Stream snapshots can't go to standard out".into(),
            ));
        }
        if locations.contains(&StreamLocation::File) {
            return Err(Failure(
                3,
                "java.lang.IllegalStateException: Stream snapshots can't go to a file".into(),
            ));
        }
        // A snapshot writes directly to the superclass's ByteArrayOutputStream.
        // The size is an initial capacity even if Buffer was not requested.
        let size = settings.getBufferSize();
        Ok(Self {
            bufferStream: Vec::with_capacity(if size < 0 { 32 } else { size as usize }),
        })
    }

    pub fn read<I: SnapshotInput + ?Sized>(&mut self, processStream: &mut I) -> io::Result<()> {
        let mut buf = [0; STREAM_BLOCK_TRANSFER_SIZE];
        // Like ByteArrayOutputStream.flush(), flushing this Vec is a no-op.
        // Bytes already appended remain visible if either operation fails.
        while let Some(count) = processStream.read(&mut buf)? {
            let bytes = buf.get(..count).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "Invalid input stream read count",
                )
            })?;
            self.bufferStream.extend_from_slice(bytes);
            if processStream.available()? == 0 {
                break;
            }
        }
        Ok(())
    }

    pub fn toString(&self) -> Cow<'_, str> {
        self.getBufferString()
    }
}

impl StreamOutput for CapturedStreamOutputSnapshot {
    fn getBufferBytes(&self) -> &[u8] {
        &self.bufferStream
    }

    fn isBufferTruncated(&self) -> bool {
        false
    }
}
