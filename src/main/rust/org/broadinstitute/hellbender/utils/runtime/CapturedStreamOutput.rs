//! A process stream may have several simultaneous destinations. Continue
//! draining the pipe after reaching the buffer threshold.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, hard_thresholding_output_stream::HardThresholdingOutputStream,
    output_stream_settings::OutputStreamSettings, process_controller_base::badInput,
    stream_location::StreamLocation, stream_output::StreamOutput,
};
use std::{
    fs::{File, OpenOptions},
    io::{self, Read, Write},
};
pub const STREAM_BLOCK_TRANSFER_SIZE: usize = 4096;
#[derive(Default)]
pub struct CapturedStreamOutput {
    buffer: Vec<u8>,
    bufferTruncated: bool,
}
impl StreamOutput for CapturedStreamOutput {
    fn getBufferBytes(&self) -> &[u8] {
        &self.buffer
    }
    fn isBufferTruncated(&self) -> bool {
        self.bufferTruncated
    }
}
enum Buffer {
    None,
    Unlimited(Vec<u8>),
    Limited(HardThresholdingOutputStream),
}
pub(crate) struct OutputCapture {
    buffer: Buffer,
    file: Option<File>,
    print: bool,
}
impl OutputCapture {
    pub(crate) fn new(settings: &OutputStreamSettings) -> HtsResult<Self> {
        let locations = settings.getStreamLocations();
        let limit = settings.getBufferSize();
        let buffer = if !locations.contains(&StreamLocation::Buffer) {
            Buffer::None
        } else if limit < 0 {
            Buffer::Unlimited(Vec::new())
        } else {
            Buffer::Limited(HardThresholdingOutputStream::new(limit as usize))
        };
        let file = if let Some(path) = settings.getOutputFile() {
            let append = settings.isAppendFile();
            Some(
                OpenOptions::new()
                    .create(true)
                    .write(true)
                    .append(append)
                    .truncate(!append)
                    .open(path)
                    .map_err(|e| badInput(path, &e))?,
            )
        } else {
            None
        };
        Ok(Self {
            buffer,
            file,
            print: locations.contains(&StreamLocation::Standard),
        })
    }
    fn drain(
        &mut self,
        mut input: impl Read,
        mut standard: Option<&mut dyn Write>,
    ) -> io::Result<()> {
        let mut block = [0; STREAM_BLOCK_TRANSFER_SIZE];
        let result = loop {
            let n = match input.read(&mut block) {
                Ok(0) => break Ok(()),
                Ok(n) => n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => break Err(e),
            };
            let bytes = &block[..n];
            match &mut self.buffer {
                Buffer::None => (),
                Buffer::Limited(dst) => dst.write(bytes),
                Buffer::Unlimited(dst) => dst.extend_from_slice(bytes),
            }
            if let Some(f) = &mut self.file {
                if let Err(e) = f.write_all(bytes) {
                    break Err(e);
                }
            }
            if let Some(w) = standard.as_deref_mut() {
                if let Err(e) = w.write_all(bytes) {
                    break Err(e);
                }
            }
        };
        if let Some(f) = &mut self.file {
            f.flush()?;
        }
        if let Some(w) = standard {
            w.flush()?;
        }
        result
    }
    fn finish(self) -> CapturedStreamOutput {
        match self.buffer {
            Buffer::None => CapturedStreamOutput::default(),
            Buffer::Limited(dst) => CapturedStreamOutput {
                bufferTruncated: dst.isThresholdExceeded(),
                buffer: dst.intoBytes(),
            },
            Buffer::Unlimited(buffer) => CapturedStreamOutput {
                buffer,
                bufferTruncated: false,
            },
        }
    }
    pub(crate) fn call(
        mut self,
        input: impl Read,
        standard: &mut dyn Write,
    ) -> CapturedStreamOutput {
        // The Java controller logs an I/O failure and returns the bytes read so far.
        let print = self.print;
        if let Err(e) = self.drain(input, print.then_some(standard)) {
            eprintln!("Error reading process output: {e}");
        }
        self.finish()
    }
}
impl CapturedStreamOutput {
    pub fn read(
        input: impl Read,
        limit: usize,
        standard: Option<&mut dyn Write>,
    ) -> io::Result<Self> {
        let mut capture = OutputCapture {
            buffer: if standard.is_some() {
                Buffer::None
            } else {
                Buffer::Limited(HardThresholdingOutputStream::new(limit))
            },
            file: None,
            print: standard.is_some(),
        };
        capture.drain(input, standard)?;
        Ok(capture.finish())
    }
}
