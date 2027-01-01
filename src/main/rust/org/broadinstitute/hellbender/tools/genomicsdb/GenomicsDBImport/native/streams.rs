//! Feed complete VCF records from local feature readers to the Rust importer.
use super::Plan;
use rugatk_genomicsdb::loader::vcf2tiledb::PartitionDictionary;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VCFWriter, Allele, VariantContext},
    vcf::{VCFEncoder, VCFStreamCursor, VCFStreamReader, VCFStreamRecord},
};
use std::{collections::HashMap, io, path::Path, sync::OnceLock};

struct Stream<'a> {
    path: &'a str,
    rows: VCFStreamCursor<'a>,
    first: Option<VCFStreamRecord>,
    encoder: VCFEncoder,
    capacity: usize,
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

    fn next_block(&mut self, block: &mut String) -> io::Result<()> {
        block.clear();
        if !self.pending.is_empty() {
            self.ensure_capacity(self.pending.len())?;
            block.push_str(&self.pending);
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
            let mark = block.len();
            // VCFStreamCodec checks the entire reference line before forwarding it.
            let needs_ascii_check = matches!(&vc, VCFStreamRecord::Parsed(_));
            match vc {
                VCFStreamRecord::ReferenceBlock { line, .. } => block.push_str(&line),
                VCFStreamRecord::Parsed(vc) => self
                    .encoder
                    .write(&mut *block, &vc)
                    .map_err(io::Error::other)?,
            }
            block.push('\n');
            if needs_ascii_check && !block[mark..].is_ascii() {
                return Err(io::Error::other(
                    "Non-ASCII VCF record in GenomicsDB stream",
                ));
            }
            if block.len() > self.capacity {
                if mark != 0 {
                    self.pending.push_str(&block[mark..]);
                    block.truncate(mark);
                    break;
                }
                self.ensure_capacity(block.len())?;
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

    // load_batch passes an empty buffer whose previous records have all
    // been consumed. Serial readers fill it in place. Workers take ownership
    // while decoding and transfer the same allocation back to the loader.
    fn next_block(&mut self, index: usize, block: &mut String) -> io::Result<()> {
        let unknown = || io::Error::other("Unknown VCF stream");
        match self {
            Self::Serial(streams) => {
                let stream = streams.get_mut(index).ok_or_else(unknown)?;
                stream.next_block(block)
            }
            Self::Parallel {
                workers,
                count,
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
                        block.clear();
                        return Ok(());
                    }
                    let ready = worker.response.recv().map_err(io::Error::other)??;
                    if ready.is_empty() {
                        worker.exhausted = true;
                        block.clear();
                        return Ok(());
                    }
                    // The loader has released the previous buffer.
                    let spare = std::mem::replace(block, ready);
                    worker
                        .request
                        .send((0, spare))
                        .map_err(|_| io::Error::other("VCF reader closed"))?;
                    return Ok(());
                }
                // A worker shared by several inputs cannot predict which
                // one will be requested next. Preserve the on-demand path.
                let worker = &workers[index * workers.len() / *count];
                worker
                    .request
                    .send((index - worker.first, std::mem::take(block)))
                    .map_err(|_| io::Error::other("VCF reader closed"))?;
                *block = worker.response.recv().map_err(io::Error::other)??;
                Ok(())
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
    /// The requested pool size is an upper bound. A reader can hold an
    /// input and its index while another partition already owns all output
    /// streams. Stay within the calling process's descriptor budget without
    /// changing the soft limit or the order in which batches are published.
    #[cfg(target_os = "linux")]
    fn interval_workers(plan: &Plan, rows: usize, requested: usize) -> usize {
        if requested <= 1 {
            return requested;
        }
        let available = || {
            let limits = std::fs::read_to_string("/proc/self/limits").ok()?;
            let text = limits.lines().find_map(|s| s.strip_prefix("Max open files"))?;
            let soft = text.split_whitespace().next()?.parse::<usize>().ok()?;
            // Counting the directory itself leaves one spare descriptor.
            let open = std::fs::read_dir("/proc/self/fd").ok()?.count();
            Some(soft.saturating_sub(open))
        };
        let Some(available) = available() else {
            return requested;
        };
        let per_partition = plan.open_fragment_files().saturating_add(rows.saturating_mul(2));
        requested.min((available / per_partition).max(1))
    }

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
            // This reader belongs to exactly one partition and one contig.
            let result = VCFStreamReader::openForChromosome(
                Path::new(path), index.map(Path::new), contig,
            );
            result.map_err(|e| {
                // Preserve the Tribble cause. Re-checking index paths here can
                // misclassify malformed data and races with file creation.
                let detail=e.to_string();
                if !detail.starts_with("An index is required, but none found with file ending ") {return e;}
                use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
                let Ok(input) = HtsPath::new(path) else { return e };
                let uri = input.getURI();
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

    /// GenomicsDBImporter.iterateOverSamplesInBatches. Each batch commits
    /// all of its disjoint partitions before any reader in the next batch
    /// is opened. The last batch may cover fewer rows than the others.
    #[allow(non_snake_case)]
    pub(super) fn iterateOverSamplesInBatches(
        &self,
        plan: &Plan,
        dictionary: &PartitionDictionary<'_>,
        limit: i32,
        size: i32,
        mut on_batch: impl FnMut(i32, i32) -> io::Result<()>,
    ) -> io::Result<()> {
        if size <= 0 || self.samples.is_empty() || self.samples.len() > i32::MAX as usize {
            return Err(io::Error::other("Invalid GenomicsDB batch size"));
        }
        let size = size as usize;
        let total = self.samples.len().div_ceil(size);
        // Do not pre-open readers or validate later array paths early.
        // Cache only immutable plans actually used by the first batch.
        // Keep the estimated cache size within one partition buffer even
        // for an exome with hundreds of thousands of small intervals.
        let mut budget = self.partition_capacity;
        let cached = if total > 1 {
            self.intervals.iter().skip(1).take_while(|(contig, _, _)| {
                if let Some(rest) = budget.checked_sub(plan.partition_bytes(contig)) {
                    budget = rest;
                    true
                } else {
                    false
                }
            }).count()
        } else {
            0
        };
        let plans: Vec<OnceLock<Plan>> = (0..cached).map(|_| OnceLock::new()).collect();
        for batch in 0..total {
            let begin = batch * size;
            let end = (begin + size).min(self.samples.len());
            self.iterateOverChromosomeIntervals(
                plan,
                dictionary,
                &plans,
                limit,
                begin as i64,
                (end - 1) as i64,
            )?;
            on_batch((batch + 1) as i32, total as i32)?;
        }
        Ok(())
    }

    /// GenomicsDBImporter.executeImport submits one task per partition.
    /// The interval pool replaces rather than multiplies the reader pool.
    /// Each task opens its own indexed streams and publishes one array.
    #[allow(non_snake_case)]
    fn iterateOverChromosomeIntervals(
        &self,
        first: &Plan,
        dictionary: &PartitionDictionary<'_>,
        plans: &[OnceLock<Plan>],
        limit: i32,
        begin: i64,
        last: i64,
    ) -> io::Result<()> {
        let count = self.intervals.len();
        if count == 0 || count > i32::MAX as usize || limit < 1 {
            return Err(io::Error::other("Invalid GenomicsDB partition count"));
        }
        if count == 1 {
            return self.rank(first, 0, begin, last);
        }
        let run = |i: usize| {
            if i == 0 {
                return self.rank(first, 0, begin, last);
            }
            let slot = plans.get(i - 1);
            if let Some(plan) = slot.and_then(OnceLock::get) {
                return self.rank(plan, i as i32, begin, last);
            }
            let plan = first.next_with_dictionary(dictionary, &self.intervals[i])?;
            self.rank(&plan, i as i32, begin, last)?;
            if let Some(slot) = slot {
                // Each rank runs once and the next batch starts only after
                // all workers have joined. No writer or reader is retained.
                let _ = slot.set(plan);
            }
            Ok(())
        };
        let width = count.min(limit as usize);
        #[cfg(target_os = "linux")]
        let width = Self::interval_workers(first, (last - begin + 1) as usize, width);
        if width == 1 {
            for i in 0..count {
                run(i)?;
            }
            return Ok(());
        }
        use std::sync::atomic::{AtomicUsize, Ordering};
        let next = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(width);
            for worker in 0..width {
                handles.push(
                    std::thread::Builder::new()
                        .name(format!("GenomicsDB-partition-{worker}"))
                        .spawn_scoped(scope, || loop {
                            let rank = next.fetch_add(1, Ordering::Relaxed);
                            if rank >= count {
                                return None;
                            }
                            if let Err(error) = run(rank) {
                                return Some((rank, error));
                            }
                        })?,
                );
            }
            // Futures in the original importer are joined in partition
            // order. Prefer the first failing rank, independent of timing.
            let mut failure = None;
            for task in handles {
                if let Some((rank, error)) = task
                    .join()
                    .map_err(|_| io::Error::other("GenomicsDB interval worker panicked"))?
                {
                    if failure
                        .as_ref()
                        .is_none_or(|(previous, _)| rank < *previous)
                    {
                        failure = Some((rank, error));
                    }
                }
            }
            match failure {
                Some((_, error)) => Err(error),
                None => Ok(()),
            }
        })
    }

    pub(super) fn rank(&self, plan: &Plan, rank: i32, first: i64, last: i64) -> io::Result<()> {
        let entries = &self.samples[first as usize..(last as usize + 1).min(self.samples.len())];
        let count = entries.len();
        let capacity = self.partition_capacity / count;
        if !self.parallel() {
            return self.with_readers(rank, entries, capacity, |streams| {
                self.load(plan, rank, first as usize, Readers::Serial(streams))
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
                                    let result = stream.next_block(&mut block).map(|_| block);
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
                first as usize,
                Readers::Parallel {
                    workers,
                    count,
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
    fn load(
        &self,
        plan: &Plan,
        rank: i32,
        first: usize,
        mut readers: Readers<'_>,
    ) -> io::Result<()> {
        if rank < 0
            || rank as usize >= self.intervals.len()
            || first >= self.samples.len()
            || readers.len() > self.samples.len() - first
        {
            return Err(io::Error::other("Invalid GenomicsDB partition reader set"));
        }
        let result = plan.load_batch(first, readers.len(), |row, block| {
            readers.next_block(row, block)
        });
        if let Readers::Serial(streams) = &mut readers {
            for stream in streams {
                stream.rows.close();
            }
        }
        result
    }
}
