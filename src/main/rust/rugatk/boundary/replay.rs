//! Recording and replay of boundary traffic.
//!
//! [`RecordingChannel`] wraps any channel and appends every call (service, op, handle,
//! request bytes, final status, response bytes) to a file. [`ReplayChannel`] answers from
//! such a file with no JVM: each request must equal the recorded one byte for byte, so a
//! replayed run proves the Rust side issued exactly the same calls and effects in the same
//! order. Unit tests of ported logic use recordings of real runs to run fast without Java.
//!
//! A real run records when `RUGATK_RECORD=<file>` is set (see `rugatk::launch`).
//!
//! File format: the 8 bytes `RGKREC1\n`, then per call
//! `u32 service | u32 op | i64 handle | u32 status | u64 request length | request |
//! u64 response length | response` (little-endian).

use super::channel::{Channel, ChannelError, Status, TransportStats};
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

pub const MAGIC: &[u8; 8] = b"RGKREC1\n";

/// One recorded call.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Exchange {
    pub service: u32,
    pub op: u32,
    pub handle: i64,
    pub status: Status,
    pub request: Vec<u8>,
    pub response: Vec<u8>,
}

/// Reads a recording.
pub fn read_recording(path: &Path) -> Result<Vec<Exchange>, ChannelError> {
    let mut bytes = Vec::new();
    File::open(path)
        .and_then(|mut f| f.read_to_end(&mut bytes))
        .map_err(|e| ChannelError(format!("{}: {e}", path.display())))?;
    parse_recording(&bytes).map_err(|e| ChannelError(format!("{}: {}", path.display(), e.0)))
}

/// Parses recording bytes.
pub fn parse_recording(bytes: &[u8]) -> Result<Vec<Exchange>, ChannelError> {
    if !bytes.starts_with(MAGIC) {
        return Err(ChannelError("not a RuGATK recording".into()));
    }
    let mut at = MAGIC.len();
    let mut out = Vec::new();
    let take = |at: &mut usize, n: usize| -> Result<&[u8], ChannelError> {
        let end = at
            .checked_add(n)
            .filter(|&e| e <= bytes.len())
            .ok_or_else(|| ChannelError(format!("recording truncated at byte {at}")))?;
        let s = &bytes[*at..end];
        *at = end;
        Ok(s)
    };
    while at < bytes.len() {
        let service = u32::from_le_bytes(take(&mut at, 4)?.try_into().expect("4 bytes"));
        let op = u32::from_le_bytes(take(&mut at, 4)?.try_into().expect("4 bytes"));
        let handle = i64::from_le_bytes(take(&mut at, 8)?.try_into().expect("8 bytes"));
        let status = match u32::from_le_bytes(take(&mut at, 4)?.try_into().expect("4 bytes")) {
            0 => Status::Ok,
            1 => Status::Exception,
            3 => Status::Protocol,
            s => return Err(ChannelError(format!("recorded status {s}"))),
        };
        let n = u64::from_le_bytes(take(&mut at, 8)?.try_into().expect("8 bytes")) as usize;
        let request = take(&mut at, n)?.to_vec();
        let n = u64::from_le_bytes(take(&mut at, 8)?.try_into().expect("8 bytes")) as usize;
        let response = take(&mut at, n)?.to_vec();
        out.push(Exchange {
            service,
            op,
            handle,
            status,
            request,
            response,
        });
    }
    Ok(out)
}

/// Appends one exchange in the file format.
pub fn write_exchange(out: &mut impl Write, e: &Exchange) -> std::io::Result<()> {
    out.write_all(&e.service.to_le_bytes())?;
    out.write_all(&e.op.to_le_bytes())?;
    out.write_all(&e.handle.to_le_bytes())?;
    out.write_all(&(e.status as u32).to_le_bytes())?;
    out.write_all(&(e.request.len() as u64).to_le_bytes())?;
    out.write_all(&e.request)?;
    out.write_all(&(e.response.len() as u64).to_le_bytes())?;
    out.write_all(&e.response)
}

/// Records the traffic of an inner channel.
pub struct RecordingChannel {
    inner: Box<dyn Channel>,
    out: BufWriter<File>,
    request_copy: Vec<u8>,
    error: Option<String>,
}

impl RecordingChannel {
    pub fn create(inner: Box<dyn Channel>, path: &Path) -> Result<Self, ChannelError> {
        let mut out = BufWriter::new(
            File::create(path).map_err(|e| ChannelError(format!("{}: {e}", path.display())))?,
        );
        out.write_all(MAGIC)
            .map_err(|e| ChannelError(format!("{}: {e}", path.display())))?;
        Ok(RecordingChannel {
            inner,
            out,
            request_copy: Vec::new(),
            error: None,
        })
    }
}

impl Channel for RecordingChannel {
    fn request(&mut self) -> &mut Vec<u8> {
        self.inner.request()
    }

    fn send(&mut self, service: u32, op: u32, handle: i64) -> Result<(Status, &[u8]), ChannelError> {
        self.request_copy.clear();
        self.request_copy.extend_from_slice(self.inner.request());
        let (status, bytes) = self.inner.send(service, op, handle)?;
        let e = Exchange {
            service,
            op,
            handle,
            status,
            request: std::mem::take(&mut self.request_copy),
            response: bytes.to_vec(),
        };
        if let Err(err) = write_exchange(&mut self.out, &e).and_then(|_| self.out.flush()) {
            self.error.get_or_insert(err.to_string());
        }
        self.request_copy = e.request;
        Ok((status, bytes))
    }

    fn describe(&self) -> String {
        match &self.error {
            Some(e) => format!("recording({}; write failed: {e})", self.inner.describe()),
            None => format!("recording({})", self.inner.describe()),
        }
    }

    fn stats(&self) -> TransportStats {
        self.inner.stats()
    }
}

/// Answers calls from a recording, checking that every request matches.
pub struct ReplayChannel {
    exchanges: Vec<Exchange>,
    next: usize,
    request: Vec<u8>,
    stats: TransportStats,
}

impl ReplayChannel {
    pub fn new(exchanges: Vec<Exchange>) -> ReplayChannel {
        ReplayChannel {
            exchanges,
            next: 0,
            request: Vec::new(),
            stats: TransportStats::default(),
        }
    }

    pub fn open(path: &Path) -> Result<ReplayChannel, ChannelError> {
        Ok(ReplayChannel::new(read_recording(path)?))
    }

    /// Number of recorded calls not yet replayed.
    pub fn remaining(&self) -> usize {
        self.exchanges.len() - self.next
    }
}

impl Channel for ReplayChannel {
    fn request(&mut self) -> &mut Vec<u8> {
        &mut self.request
    }

    fn send(&mut self, service: u32, op: u32, handle: i64) -> Result<(Status, &[u8]), ChannelError> {
        let i = self.next;
        let e = self.exchanges.get(i).ok_or_else(|| {
            ChannelError(format!(
                "call {i} (service {service} op {op}) is past the end of the recording"
            ))
        })?;
        if (e.service, e.op, e.handle) != (service, op, handle) {
            return Err(ChannelError(format!(
                "call {i}: service {service} op {op} handle {handle}, recorded service {} op {} handle {}",
                e.service, e.op, e.handle
            )));
        }
        if e.request != self.request {
            let at = e
                .request
                .iter()
                .zip(&self.request)
                .position(|(a, b)| a != b)
                .unwrap_or(e.request.len().min(self.request.len()));
            return Err(ChannelError(format!(
                "call {i} (service {service} op {op}): request differs from the recording at byte {at} \
                 ({} bytes now, {} recorded)",
                self.request.len(),
                e.request.len()
            )));
        }
        self.next += 1;
        self.stats.transport_calls += 1;
        self.stats.request_bytes += self.request.len() as u64;
        self.stats.response_bytes += e.response.len() as u64;
        Ok((e.status, &e.response))
    }

    fn describe(&self) -> String {
        "replay".into()
    }

    fn stats(&self) -> TransportStats {
        self.stats
    }
}
