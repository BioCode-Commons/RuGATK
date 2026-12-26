//! Feed complete VCF records from local feature readers to the Rust importer.
use super::Plan;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VCFWriter, Allele, VariantContext},
    vcf::{VCFEncoder, VCFStreamCursor, VCFStreamReader, VCFStreamRecord},
};
use std::{collections::HashMap, io, path::Path};

struct Stream<'a> {
    path: &'a str,
    rows: VCFStreamCursor<'a>,
    first: Option<VCFStreamRecord>,
    encoder: VCFEncoder,
    capacity: usize,
    block: String,
    pending: String,
}

fn unmixed_mnp_ignoring_non_ref(vc: &VariantContext) -> bool {
    let length = vc.getReference().length();
    length >= 2
        && vc.getAlleles().iter().all(|allele| {
            if allele.isSymbolic() {
                allele == &Allele::NON_REF_ALLELE
            } else {
                allele.length() == length
            }
        })
}

fn check_variant(record: &VCFStreamRecord, path: &str) -> io::Result<()> {
    // The encoder can pass a reference block through only for a one-base REF.
    let VCFStreamRecord::Parsed(vc) = record else {
        return Ok(());
    };
    if unmixed_mnp_ignoring_non_ref(vc) {
        let path = std::path::absolute(path)?;
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                concat!(
                    "Bad input: GenomicsDBImport does not support GVCFs with MNPs. ",
                    "MNP found at {}:{:2} in VCF {:3}"
                ),
                vc.getContig(),
                vc.getStart(),
                path.display()
            ),
        ));
    }
    Ok(())
}

impl Stream<'_> {
    fn ensure_capacity(&mut self, n: usize) -> io::Result<()> {
        while n > self.capacity {
            self.capacity = self
                .capacity
                .checked_mul(2)
                .and_then(|v| v.checked_add(1))
                .ok_or_else(|| io::Error::other("VCF buffer size overflow"))?;
        }
        Ok(())
    }

    fn next_block(&mut self) -> io::Result<()> {
        self.block.clear();
        if !self.pending.is_empty() {
            self.ensure_capacity(self.pending.len())?;
            self.block.push_str(&self.pending);
            self.pending.clear();
        }
        loop {
            let vc = match self.first.take() {
                Some(vc) => vc,
                None => {
                    let Some(vc) = self.rows.next().transpose()? else {
                        break;
                    };
                    check_variant(&vc, self.path)?;
                    vc
                }
            };
            let mark = self.block.len();
            // VCFStreamCodec checks the entire reference line before forwarding it.
            let needs_ascii_check = matches!(&vc, VCFStreamRecord::Parsed(_));
            match vc {
                VCFStreamRecord::ReferenceBlock { line, .. } => self.block.push_str(&line),
                VCFStreamRecord::Parsed(vc) => self
                    .encoder
                    .write(&mut self.block, &vc)
                    .map_err(io::Error::other)?,
            }
            self.block.push('\n');
            if needs_ascii_check && !self.block[mark..].is_ascii() {
                return Err(io::Error::other(
                    "Non-ASCII VCF record in GenomicsDB stream",
                ));
            }
            if self.block.len() > self.capacity {
                if mark != 0 {
                    self.pending.push_str(&self.block[mark..]);
                    self.block.truncate(mark);
                    break;
                }
                self.ensure_capacity(self.block.len())?;
            }
        }
        Ok(())
    }
}

// A VCFFileReader and its borrowed query cursor stay on the thread that
// opened them. Only readiness notifications and owned VCF blocks cross
// threads. The request/reply exchange reuses the caller's allocation.
struct Worker {
    first: usize,
    request: std::sync::mpsc::Sender<(usize, String)>,
    response: std::sync::mpsc::Receiver<io::Result<String>>,
    exhausted: bool,
}
enum Readers<'a> {
    Serial(Vec<Stream<'a>>),
    Parallel {
        workers: Vec<Worker>,
        count: usize,
        current: String,
        started: bool,
    },
}
impl Readers<'_> {
    fn len(&self) -> usize {
        match self {
            Self::Serial(rows) => rows.len(),
            Self::Parallel { count, .. } => *count,
        }
    }

    fn next_block(&mut self, index: usize) -> io::Result<&str> {
        let unknown = || io::Error::other("Unknown VCF stream");
        match self {
            Self::Serial(streams) => {
                let stream = streams.get_mut(index).ok_or_else(unknown)?;
                stream.next_block()?;
                Ok(&stream.block)
            }
            Self::Parallel {
                workers,
                count,
                current,
                started,
            } => {
                if index >= *count {
                    return Err(unknown());
                }
                // The loader asks for every stream once after setup, then
                // issues requests in exhaustion order. When each stream has
                // its own reader we can overlap parsing with loading.
                // Exactly one response (including a possible error) is
                // outstanding per active stream. Only the requested stream
                // can supply bytes or an error to this callback.
                if workers.len() == *count && *count > 1 {
                    if !*started {
                        for worker in workers.iter() {
                            worker
                                .request
                                .send((0, String::new()))
                                .map_err(|_| io::Error::other("VCF reader closed"))?;
                        }
                        *started = true;
                    }
                    let worker = &mut workers[index];
                    if worker.exhausted {
                        return Ok("");
                    }
                    let ready = worker.response.recv().map_err(io::Error::other)??;
                    if ready.is_empty() {
                        worker.exhausted = true;
                        return Ok("");
                    }
                    // The loader has released the previous buffer.
                    let spare = std::mem::replace(current, ready);
                    worker
                        .request
                        .send((0, spare))
                        .map_err(|_| io::Error::other("VCF reader closed"))?;
                    return Ok(current);
                }
                // A worker shared by several inputs cannot predict which
                // one will be requested next. Preserve the on-demand path.
                let worker = &workers[index * workers.len() / *count];
                worker
                    .request
                    .send((index - worker.first, std::mem::take(current)))
                    .map_err(|_| io::Error::other("VCF reader closed"))?;
                *current = worker.response.recv().map_err(io::Error::other)??;
                Ok(current)
            }
        }
    }
}

pub(super) struct Inputs<'a> {
    pub samples: &'a [(String, String)],
    pub indices: &'a HashMap<String, String>,
    pub intervals: &'a [(String, i32, i32)],
    pub partition_capacity: usize,
    pub reader_threads: i32,
}

impl Inputs<'_> {
    fn with_readers(
        &self,
        rank: i32,
        entries: &[(String, String)],
        capacity: usize,
        consume: impl FnOnce(Vec<Stream<'_>>) -> io::Result<()>,
    ) -> io::Result<()> {
        let (contig, start, end) = &self.intervals[rank as usize];
        let mut readers=entries.iter().map(|(sample,path)|{
            let index=self.indices.get(sample);
            let result = VCFStreamReader::open(Path::new(path), index.map(Path::new));
            result.map_err(|e| {
                let Ok(absolute)=std::path::absolute(path) else{return e};
                let uri=format!("file://{}",absolute.display());
                // Preserve the Tribble cause. Re-checking index paths here can
                // misclassify malformed data and races with file creation.
                let detail=e.to_string();
                if !detail.starts_with("An index is required, but none found with file ending ") {return e;}
                let msg=format!("Failed to create reader from {uri} because of the following error:\n\t{detail}");
                let reason=if self.parallel(){
                    format!("Couldn't read file. Error was: Failure while waiting for FeatureReader to initialize  with exception: org.broadinstitute.hellbender.exceptions.UserException: {msg}")
                }else{msg};
                io::Error::new(io::ErrorKind::InvalidInput,reason)
            })
        }).collect::<io::Result<Vec<_>>>()?;
        let mut streams = Vec::with_capacity(entries.len());
        // Validate each header and account for its encoded size. The Rust
        // loader needs no copy of the encoded header after this step.
        let mut bytes = String::new();
        for ((_, path), reader) in entries.iter().zip(readers.iter_mut()) {
            let header = reader.getHeader().clone();
            // GenomicsDBImporterStreamWrapper fetches the first record before
            // setup_loader. A bad first record must leave no TileDB array.
            let mut rows = reader.query(contig, *start, *end)?;
            let first = rows.next().transpose()?;
            if let Some(vc) = &first {
                check_variant(vc, path)?;
            }
            bytes.clear();
            VCFWriter::writeHeaderTo(&header, &mut bytes, VCFWriter::getVersionLine(), path)?;
            if !bytes.is_ascii() {
                return Err(io::Error::other("Non-ASCII VCF stream header"));
            }
            let mut stream = Stream {
                path,
                rows,
                first,
                encoder: VCFEncoder::new(header, false, false),
                capacity,
                block: String::new(),
                pending: String::new(),
            };
            stream.ensure_capacity(bytes.len())?;
            streams.push(stream);
        }
        drop(bytes);
        consume(streams)?;
        for reader in &mut readers {
            reader.close()?;
        }
        Ok(())
    }

    // initializeInputPreloadExecutorService falls back to serial operation
    // when more than one interval is present.
    fn parallel(&self) -> bool {
        self.reader_threads > 1 && self.intervals.len() == 1
    }

    pub(super) fn rank(&self, plan: &Plan, rank: i32, first: i64, last: i64) -> io::Result<()> {
        let entries = &self.samples[first as usize..(last as usize + 1).min(self.samples.len())];
        let count = entries.len();
        let capacity = self.partition_capacity / count;
        if !self.parallel() {
            return self.with_readers(rank, entries, capacity, |streams| {
                self.load(plan, rank, Readers::Serial(streams))
            });
        }
        use std::sync::mpsc::channel;
        std::thread::scope(|scope| {
            let n = count.min(self.reader_threads as usize);
            let mut handles = Vec::with_capacity(n);
            let mut workers = Vec::with_capacity(n);
            let mut opening = Vec::with_capacity(n);
            for j in 0..n {
                let first = (j * count).div_ceil(n);
                let end = ((j + 1) * count).div_ceil(n);
                let (ready, receiver) = channel();
                let (request, requests) = channel::<(usize, String)>();
                let (responses, response) = channel();
                // Each group begins on the first index whose integer
                // index*n/count selects this worker. Uneven final batches
                // have the same ordering as the original input vector.
                let handle = std::thread::Builder::new()
                    .name(format!("readerInitializer-thread-{j}"))
                    .spawn_scoped(scope, move || {
                        let mut started = false;
                        let result = self.with_readers(
                            rank,
                            &entries[first..end],
                            capacity,
                            |mut streams| {
                                started = true;
                                if ready.send(Ok(())).is_err() {
                                    return Ok(());
                                }
                                for (idx, mut block) in requests {
                                    let stream = &mut streams[idx];
                                    std::mem::swap(&mut block, &mut stream.block);
                                    let result = stream
                                        .next_block()
                                        .map(|_| std::mem::take(&mut stream.block));
                                    if responses.send(result).is_err() {
                                        break;
                                    }
                                }
                                for stream in &mut streams {
                                    stream.rows.close();
                                }
                                Ok(())
                            },
                        );
                        if !started {
                            if let Err(e) = result {
                                let _ = ready.send(Err(e));
                            }
                            Ok(())
                        } else {
                            result
                        }
                    })?;
                opening.push(receiver);
                workers.push(Worker {
                    first,
                    request,
                    response,
                    exhausted: false,
                });
                handles.push(handle);
            }
            // Match Future.get in insertion order even when another reader
            // reports a failure sooner. Dropping workers releases all waiters.
            for receiver in opening {
                receiver.recv().map_err(io::Error::other)??;
            }
            let result = self.load(
                plan,
                rank,
                Readers::Parallel {
                    workers,
                    count,
                    current: String::new(),
                    started: false,
                },
            );
            for handle in handles {
                handle
                    .join()
                    .map_err(|_| io::Error::other("VCF preload worker panicked"))??;
            }
            result
        })
    }
    fn load(&self, plan: &Plan, rank: i32, mut readers: Readers<'_>) -> io::Result<()> {
        if rank != 0 || readers.len() != self.samples.len() {
            return Err(io::Error::other("Invalid single-partition reader set"));
        }
        let result = plan.load(|row, block| {
            block.push_str(readers.next_block(row)?);
            Ok(())
        });
        if let Readers::Serial(streams) = &mut readers {
            for stream in streams {
                stream.rows.close();
            }
        }
        result
    }
}
