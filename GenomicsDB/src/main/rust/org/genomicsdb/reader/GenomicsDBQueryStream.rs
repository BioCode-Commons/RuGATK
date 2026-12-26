//! Local GenomicsDBQueryStream. No loader process, JVM or native query handle.
#[path = "GenomicsDBQueryStream/reference_blocks.rs"]
pub(crate) mod reference_blocks;

use rugatk_genomicsdb::genomicsdb::query_variants::{ExportConfiguration, Record};
use std::{
    io::{self, Read},
    sync::mpsc::{sync_channel, Receiver},
    thread::{self, JoinHandle},
};

use rugatk_genomicsdb::query_operations::broad_combined_gvcf::bcf::BcfWriter;

/// The general iterator consumes a bounded VCF stream. By-variant
/// traversal instead calls visit directly on its own thread.
pub struct GenomicsDBQueryStream {
    current: io::Cursor<Vec<u8>>,
    chunks: Option<Receiver<Vec<u8>>>,
    worker: Option<JoinHandle<io::Result<()>>>,
}

impl GenomicsDBQueryStream {
    pub fn open(
        config: &ExportConfiguration,
        interval: Option<(&str, i64, i64)>,
        bcf: bool,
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
                worker: None,
            });
        };
        let config = config.clone();
        let contig = contig.to_owned();
        let (send, chunks) = sync_channel(2);
        let worker = thread::Builder::new()
            .name("GenomicsDBQueryStream".into())
            .spawn(move || {
                let mut buf = Vec::with_capacity(256 << 10);
                let flush = |b: &mut Vec<u8>| {
                    send.send(std::mem::take(b))
                        .map_err(|_| io::Error::from(io::ErrorKind::BrokenPipe))
                };
                config.visit_encoded(&meta, &contig, start, end, false, encoder, |row| {
                    let (Record::Vcf(line) | Record::Bcf(line)) = row else {
                        return Err(io::Error::other("Unexpected compact record"));
                    };
                    buf.extend_from_slice(line);
                    if buf.len() >= 256 << 10 {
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
            worker: Some(worker),
        })
    }
    fn finish(&mut self) -> io::Result<()> {
        self.chunks.take();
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
            self.current = io::Cursor::new(chunk);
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
