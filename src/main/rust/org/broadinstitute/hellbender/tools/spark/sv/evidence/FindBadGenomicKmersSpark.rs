//! Local execution of the two original partition counting passes.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    hopscotch_map_spark::HopscotchMapSpark,
    kmer_and_count::KmerAndCount,
    reference_spark_source::ReferenceSparkSource,
    sv_annotation_utils::uniquify,
    sv_dust_filtered_kmerizer::SVDUSTFilteredKmerizer,
    sv_file_utils::{forEachKmerLine, openKmerFile, writeKmersFile},
    sv_kmer::SVKmer,
    sv_kmer_counter::CountEntry,
    sv_kmer_long::SVKmerLong,
    sv_reference_utils::{getReferenceBasesRDD, ReferenceBasesRDD},
    train_variant_annotations_model::TemporaryFiles,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    cell::Cell,
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
};

pub const REF_RECORD_LEN: i32 = 10000;
pub const REF_RECORDS_PER_PARTITION: i32 = 1024 * 1024 / REF_RECORD_LEN;
pub const MAX_KMER_FREQ: i32 = 3;
const HASH_SIZE: i32 = 2 * REF_RECORDS_PER_PARTITION;
pub(crate) const ARGUMENTS: [Spec<'static>; 3] = [
    Spec::new("k-size", "", false, false),
    Spec::new("kmer-max-dust-score", "", false, false),
    Spec::new("high-copy-fasta", "", false, false),
];

pub struct FindBadGenomicKmersSpark<'a> {
    pub outputFile: &'a str,
    pub kSize: i32,
    pub maxDUSTScore: i32,
    pub highCopyFastaFilename: Option<&'a str>,
}

impl<'a> FindBadGenomicKmersSpark<'a> {
    pub fn new(outputFile: &'a str) -> Self {
        Self { outputFile, kSize: 51, maxDUSTScore: 49, highCopyFastaFilename: None }
    }

    pub fn requiresReference(&self) -> bool {
        true
    }

    pub(crate) fn parseArguments(args: &'a ParsedArguments) -> HtsResult<Self> {
        use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
        let mut tool = Self::new(args.get("output").ok_or("Missing k-mer output")?);
        for (name, value) in [
            ("k-size", &mut tool.kSize),
            ("kmer-max-dust-score", &mut tool.maxDUSTScore),
        ] {
            if let Some(raw) = args.get(name) {
                *value = parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                    "Argument {name} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
                )))?;
            }
        }
        tool.highCopyFastaFilename = args.get("high-copy-fasta");
        Ok(tool)
    }

    pub fn runTool(
        &self,
        reference: &impl ReferenceSparkSource,
        readsDict: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<()> {
        let kmers = findBadGenomicKmers(self.kSize, self.maxDUSTScore, reference, readsDict)?;
        if let Some(path) = self.highCopyFastaFilename {
            let extra = processFasta(self.kSize, self.maxDUSTScore, path)?;
            let unique = uniquify(Some(&kmers), Some(&extra))?;
            writeKmersFile(self.outputFile, self.kSize, unique.iterator().copied())
        } else {
            writeKmersFile(self.outputFile, self.kSize, kmers)
        }
    }
}

pub fn findBadGenomicKmers(
    kSize: i32,
    maxDUSTScore: i32,
    reference: &impl ReferenceSparkSource,
    readsDict: Option<&SAMSequenceDictionary>,
) -> HtsResult<Vec<SVKmerLong>> {
    let dict = reference.getReferenceSequenceDictionary(readsDict)?
        .ok_or_else(|| gatk("No reference dictionary available"))?;
    let refRDD = getReferenceBasesRDD(
        kSize, reference, Some(&dict), REF_RECORD_LEN, REF_RECORDS_PER_PARTITION,
    )?;
    collectUbiquitousKmersInReference(kSize, maxDUSTScore, MAX_KMER_FREQ, Some(&refRDD))
}

fn gatk(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))
}

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

#[inline]
fn addCount(table: &mut HopscotchMapSpark<CountEntry>, key: SVKmerLong, count: i32) -> HtsResult<()> {
    if let Some(entry) = table.find(&key) {
        entry.count.set(entry.count.get().wrapping_add(count));
    } else {
        if count < 0 {
            return Err(invalid(format!("initializing count is negative: {count}")));
        }
        table.add(CountEntry { key, count: Cell::new(count) })?;
    }
    Ok(())
}

// Preserve the order of the first pass within each destination partition.
// A full human reference has too many distinct keys to retain all partitions
// in memory. Buffer fixed-width KmerAndCount payloads and spill full runs to
// one temporary file, independent of the number of partitions.
#[derive(Default)]
struct Partition {
    pending: Vec<[u8; 20]>,
    runs: Vec<(u64, usize)>,
}

struct Spill {
    file: File,
    _owner: TemporaryFiles,
}

impl Spill {
    fn new() -> HtsResult<Self> {
        let mut owner = TemporaryFiles::createTempDirectory(Some(&std::env::temp_dir()), |id| {
            format!("FindBadGenomicKmersSpark-{}-{id}", std::process::id())
        })?;
        let file = File::options().create_new(true).write(true).read(true)
            .open(owner.path("counts-", ".bin")).map_err(gatk)?;
        Ok(Self { file, _owner: owner })
    }
}

impl Partition {
    fn push(&mut self, entry: &CountEntry, batch: usize, spill: &mut Option<Spill>) -> HtsResult<()> {
        let mut item = KmerAndCount::withOne(entry.key);
        item.setValue(entry.count.get());
        self.pending.push(item.serialize());
        if self.pending.len() == batch {
            if spill.is_none() {
                *spill = Some(Spill::new()?);
            }
            let file = &mut spill.as_mut().unwrap().file;
            let start = file.stream_position().map_err(gatk)?;
            file.write_all(self.pending.as_flattened()).map_err(gatk)?;
            self.runs.push((start, batch));
            self.pending.clear();
        }
        Ok(())
    }

    fn reduce(
        mut self,
        spill: &mut Option<Spill>,
        maxKmerFreq: i32,
        result: &mut Vec<SVKmerLong>,
    ) -> HtsResult<()> {
        let mut counts = HopscotchMapSpark::new(HASH_SIZE);
        let mut add = |bytes| {
            let item = KmerAndCount::deserialize(bytes);
            addCount(&mut counts, item.getKey(), item.grabCount())
        };
        let mut buffer = Vec::new();
        if let Some(store) = spill {
            for (start, records) in self.runs {
                store.file.seek(SeekFrom::Start(start)).map_err(gatk)?;
                buffer.resize(records, [0u8; 20]);
                store.file.read_exact(buffer.as_flattened_mut()).map_err(gatk)?;
                for &bytes in &buffer {
                    add(bytes)?;
                }
            }
        }
        for bytes in self.pending.drain(..) {
            add(bytes)?;
        }
        result.extend(counts.iterator().filter(|e| e.count.get() > maxKmerFreq).map(|e| e.key));
        Ok(())
    }
}

pub fn collectUbiquitousKmersInReference(
    kSize: i32,
    maxDUSTScore: i32,
    maxKmerFreq: i32,
    refRDD: Option<&ReferenceBasesRDD>,
) -> HtsResult<Vec<SVKmerLong>> {
    let refRDD = refRDD.ok_or_else(|| invalid("reference bases RDD is null"))?;
    if kSize <= 0 {
        return Err(invalid("provided kmer size is non positive"));
    }
    if maxDUSTScore <= 0 {
        return Err(invalid("provided DUST filter score is non positive"));
    }
    if maxKmerFreq <= 0 {
        return Err(invalid("provided kmer frequency is non positive"));
    }

    let nPartitions = refRDD.getNumPartitions();
    let mut partitions: Vec<_> = (0..nPartitions).map(|_| Partition::default()).collect();
    let batch = (1_048_576 / nPartitions).max(1);
    let mut spill = None;
    for chunks in refRDD.partitions() {
        let mut counts = HopscotchMapSpark::new(HASH_SIZE);
        for seq in chunks {
            let windows = SVDUSTFilteredKmerizer::canonicalStream(
                seq, kSize, maxDUSTScore, SVKmerLong::default(),
            ).map_err(gatk)?;
            for kmer in windows {
                addCount(&mut counts, kmer.map_err(invalid)?, 1)?;
            }
        }
        for entry in counts.iterator() {
            // Spark HashPartitioner uses nonNegativeMod, including for MIN_VALUE.
            let target = entry.key.hashCode().rem_euclid(nPartitions as i32) as usize;
            partitions[target].push(entry, batch, &mut spill)?;
        }
    }
    let mut result = Vec::new();
    for partition in partitions {
        partition.reduce(&mut spill, maxKmerFreq, &mut result)?;
    }
    Ok(result)
}

pub fn processFasta(kSize: i32, maxDUSTScore: i32, fastaFilename: &str) -> HtsResult<Vec<SVKmerLong>> {
    let (input, _) = openKmerFile(fastaFilename)?;
    let mut kmers = Vec::new();
    let mut sequence = String::new();
    let mut append = |seq: &str| -> HtsResult<()> {
        let windows = SVDUSTFilteredKmerizer::canonicalStream(
            seq.as_bytes(), kSize, maxDUSTScore, SVKmerLong::default(),
        ).map_err(gatk)?;
        for kmer in windows {
            kmers.push(kmer.map_err(invalid)?);
        }
        Ok(())
    };
    let failed = || gatk(format!("Can't read high copy kmers fasta file {fastaFilename}"));
    forEachKmerLine(input, failed, |line| {
        if line.is_empty() {
            return Err(Failure(3,
                "java.lang.StringIndexOutOfBoundsException: String index out of range: 0".into(),
            ));
        }
        if !line.starts_with('>') {
            sequence.push_str(line);
        } else if !sequence.is_empty() {
            append(&sequence)?;
            sequence.clear();
        }
        Ok(())
    })?;
    if !sequence.is_empty() {
        append(&sequence)?;
    }
    Ok(kmers)
}
