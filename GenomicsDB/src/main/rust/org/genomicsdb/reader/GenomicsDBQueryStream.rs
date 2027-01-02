//! Local GenomicsDBQueryStream. No loader process, JVM or native query handle.
#[path = "GenomicsDBQueryStream/reference_blocks.rs"]
pub(crate) mod reference_blocks;

use rugatk_genomicsdb::genomicsdb::query_variants::{ExportConfiguration, Record};
use std::{
    io::{self, Read},
    sync::mpsc::{sync_channel, Receiver, SyncSender},
    thread::{self, JoinHandle},
};

use rugatk_genomicsdb::query_operations::broad_combined_gvcf::bcf::BcfWriter;

const CHUNK_SIZE: usize = 256 << 10;

/// The general iterator consumes a bounded VCF stream. By-variant
/// traversal instead calls visit directly on its own thread.
pub struct GenomicsDBQueryStream {
    current: io::Cursor<Vec<u8>>,
    chunks: Option<Receiver<Vec<u8>>>,
    recycle: Option<SyncSender<Vec<u8>>>,
    worker: Option<JoinHandle<io::Result<()>>>,
}

impl GenomicsDBQueryStream {
    pub fn open(
        config: &ExportConfiguration,
        interval: Option<(&str, i64, i64)>,
        bcf: bool,
    ) -> io::Result<Self> {
        Self::open_with_gt(config, interval, bcf, true)
    }
    pub(crate) fn open_with_gt(
        config: &ExportConfiguration,
        interval: Option<(&str, i64, i64)>,
        bcf: bool,
        produce_gt: bool,
    ) -> io::Result<Self> {
        let contig = interval
            .map(|v| v.0)
            .or_else(|| config.array_name.split_once('$').map(|s| s.0))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::Unsupported, "Expected a contig partition")
            })?;
        let mut meta = config.metadata(contig)?;
        let encoder = bcf
            .then(|| BcfWriter::new(&meta.header, contig))
            .transpose()?;
        let current = io::Cursor::new(if let Some(enc) = &encoder {
            enc.header().to_vec()
        } else {
            std::mem::take(&mut meta.header).into_bytes()
        });
        let Some((_, start, end)) = interval else {
            return Ok(Self {
                current,
                chunks: None,
                recycle: None,
                worker: None,
            });
        };
        let config = config.clone();
        let contig = contig.to_owned();
        let (send, chunks) = sync_channel(2);
        // Returning an empty allocation must never delay a read or shutdown.
        // The output queue is still the only source of backpressure.
        let (recycle, spares) = sync_channel(1);
        let worker = thread::Builder::new()
            .name("GenomicsDBQueryStream".into())
            .spawn(move || {
                let mut buf = Vec::new();
                let flush = |b: &mut Vec<u8>| {
                    send.send(std::mem::take(b))
                        .map_err(|_| io::Error::from(io::ErrorKind::BrokenPipe))
                };
                config.visit_encoded_with_gt(&meta, &contig, start, end, false, encoder, produce_gt, |row| {
                    let (Record::Vcf(line) | Record::Bcf(line)) = row else {
                        return Err(io::Error::other("Unexpected compact record"));
                    };
                    if buf.capacity() == 0 {
                        buf = spares.try_recv().unwrap_or_else(|_| Vec::with_capacity(CHUNK_SIZE));
                    }
                    buf.extend_from_slice(line);
                    if buf.len() >= CHUNK_SIZE {
                        flush(&mut buf)?;
                    }
                    Ok(())
                })?;
                if !buf.is_empty() {
                    flush(&mut buf)?;
                }
                Ok(())
            })?;
        Ok(Self {
            current,
            chunks: Some(chunks),
            recycle: Some(recycle),
            worker: Some(worker),
        })
    }
    fn finish(&mut self) -> io::Result<()> {
        self.chunks.take();
        self.recycle.take();
        if let Some(worker) = self.worker.take() {
            worker
                .join()
                .map_err(|_| io::Error::other("Rust GenomicsDB stream aborted"))??;
        }
        Ok(())
    }
}
impl Read for GenomicsDBQueryStream {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        let n = self.current.read(dst)?;
        if n > 0 {
            return Ok(n);
        }
        if let Some(Ok(chunk)) = self.chunks.as_ref().map(|c| c.recv()) {
            let mut used = std::mem::replace(&mut self.current, io::Cursor::new(chunk)).into_inner();
            // Skip small headers and oversized records. Read::read has
            // already copied every byte into the caller's own storage.
            if (CHUNK_SIZE..=2 * CHUNK_SIZE).contains(&used.capacity()) {
                if let Some(recycle) = &self.recycle {
                    used.clear();
                    let _ = recycle.try_send(used);
                }
            }
            self.current.read(dst)
        } else {
            self.finish()?;
            Ok(0)
        }
    }
}
impl Drop for GenomicsDBQueryStream {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}
