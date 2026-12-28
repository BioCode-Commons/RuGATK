//! Three-column SV interval files, in the original half-open coordinate system.
//! These are not BED-codec features. The start column stays unchanged.
#![allow(non_snake_case)]
use crate::{
    extract_original_alignment_records_by_name_spark::readNameFile,
    failure::{Failure, HtsResult},
    sv_interval::SVInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

fn gatk(message: String) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {message}"))
}

pub fn writeSAMFile(
    outputName: &str,
    alignments: impl IntoIterator<Item = ruhtsjdk::htsjdk::samtools::SAMRecord>,
    header: std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    preOrdered: bool,
) -> HtsResult<()> {
    writeSAMFileWith(outputName, || Ok(alignments), header, preOrdered)
}

/// Like Java's Stream.iterator(), the producer may defer materializing
/// records until after the writer opens. Always close even on input error.
pub(crate) fn writeSAMFileWith<I>(
    outputName: &str,
    produce: impl FnOnce() -> HtsResult<I>,
    header: std::sync::Arc<ruhtsjdk::htsjdk::samtools::SAMFileHeader>,
    preOrdered: bool,
) -> HtsResult<()>
where
    I: IntoIterator<Item = ruhtsjdk::htsjdk::samtools::SAMRecord>,
{
    use crate::{gkl_bgzf::SAMJDK_COMPRESSION_LEVEL, queryname_sam::writer_error};
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{SAMFileWriterFactory, SortOrder},
    };
    let path = HtsPath::new(outputName).map_err(|e| Failure(3, e.to_string()))?;
    let file = path.toPath().map_err(|e| Failure(3, e.to_string()))?;
    let mut factory = SAMFileWriterFactory::new();
    factory
        .setCompressionLevel(SAMJDK_COMPRESSION_LEVEL)
        .setUseAsyncIo(true)
        .setCreateIndex(
            preOrdered && outputName.ends_with(".bam")
                && header.getSortOrder() == SortOrder::coordinate,
        );
    let mut writer = factory
        .makeSAMOrBAMWriter(header, preOrdered, file)
        .map_err(writer_error)?;
    let result = produce().and_then(|alignments| {
        for record in alignments {
            writer.addAlignment(record).map_err(writer_error)?;
        }
        Ok(())
    });
    let close = writer.close().map_err(writer_error);
    result.and(close)
}

// Unlike the SAM dictionary lookup, ReadMetadata's name map contains
// only sequence names, without the AN aliases.
pub(crate) fn contigId(dictionary: &SAMSequenceDictionary, name: &str) -> Option<i32> {
    let id = dictionary.getSequenceIndex(name);
    (id >= 0 && dictionary.getSequenceByIndex(id)?.getSequenceName() == Some(name)).then_some(id)
}

pub fn readIntervalsFile(
    intervalsFilePath: &str, dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<SVInterval>> {
    let bytes = readNameFile(intervalsFilePath)?;
    let text = String::from_utf8_lossy(&bytes);
    let mut intervals = Vec::with_capacity(bytes.len() / 25);
    for (idx, line) in text.replace("\r\n", "\n").split_terminator(['\r','\n']).enumerate() {
        if line.starts_with('#') { continue; }
        let lineNo = idx + 1;
        // Java String.split("\t") removes empty fields at the end.
        let mut tokens = line.trim_end_matches('\t').split('\t');
        let (Some(contig),Some(start),Some(end),None) =
            (tokens.next(),tokens.next(),tokens.next(),tokens.next()) else {
                return Err(gatk(format!(
                    "Interval file {intervalsFilePath} line {lineNo} did not contain 3 columns: {line}"
                )));
            };
        let invalid = || gatk(format!("Unable to parse interval file {intervalsFilePath} line {lineNo}: {line}"));
        let id = contigId(dictionary, contig).ok_or_else(invalid)?;
        let location = SVInterval::new(
            id, start.parse().map_err(|_|invalid())?, end.parse().map_err(|_|invalid())?,
        ).map_err(|_| invalid())?;
        intervals.push(location);
    }
    Ok(intervals)
}

const READ_FILE_ERROR: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile: ";
const CREATE_FILE_ERROR: &str =
    "org.broadinstitute.hellbender.exceptions.UserException$CouldNotCreateOutputFile: ";

// Main reports UserException.getMessage(), whereas callers of the file
// APIs retain the concrete exception type as part of the diagnostic.
pub(crate) fn kmerFileMessageOnly(mut error: Failure) -> Failure {
    if error.0 == 2 {
        for prefix in [READ_FILE_ERROR, CREATE_FILE_ERROR] {
            if error.1.starts_with(prefix) {
                error.1.drain(..prefix.len());
                break;
            }
        }
    }
    error
}

// Local BucketUtils.openFile semantics shared by the k-mer list and FASTA readers.
pub(crate) fn openKmerFile(path: &str) -> HtsResult<(impl std::io::BufRead, u64)> {
    use crate::variant_walker::native::user;
    use ruhtsjdk::htsjdk::samtools::util::IOUtil;
    use std::{fs::File, io::{BufReader, Read}, path::Path};

    if path.starts_with("gs://") || path.starts_with("hdfs://") {
        return Err(Failure(69, "A local k-mer file is required.".into()));
    }
    let couldNotRead = |reason: &str| Failure(2, format!(
        "{READ_FILE_ERROR}Couldn't read file. Error was: {path} with exception: {path} ({reason})"
    ));
    let failed = |e: std::io::Error| {
        let message = e.to_string();
        let reason = message.split(" (os error ").next().unwrap_or(&message);
        couldNotRead(reason)
    };
    let meta = std::fs::metadata(path).map_err(failed)?;
    if meta.is_dir() {
        return Err(couldNotRead("Is a directory"));
    }
    let input: Box<dyn Read> = if IOUtil::hasBlockCompressedExtension(path) {
        IOUtil::openGzipFileForReading(Path::new(path)).map_err(user)?
    } else {
        Box::new(File::open(path).map_err(failed)?)
    };
    Ok((BufReader::new(input), meta.len()))
}

pub(crate) fn forEachKmerLine(
    mut input: impl std::io::BufRead,
    failure: impl Fn() -> Failure,
    mut consume: impl FnMut(&str) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut bytes = Vec::new();
    loop {
        bytes.clear();
        if input.read_until(b'\n', &mut bytes).map_err(|_| failure())? == 0 {
            return Ok(());
        }
        // BufferedReader accepts CR, LF and CRLF and retains blank lines.
        let line = String::from_utf8_lossy(&bytes);
        let body = line.strip_suffix('\n').unwrap_or(&line);
        let body = body.strip_suffix('\r').unwrap_or(body);
        for part in body.split('\r') {
            consume(part)?;
        }
    }
}

pub fn readKmersFile(
    kmersFilePath: Option<&str>,
    kSize: i32,
) -> HtsResult<crate::hopscotch_set_spark::HopscotchSetSpark<crate::sv_kmer_long::SVKmerLong>> {
    use crate::{hopscotch_set_spark::HopscotchSetSpark, sv_kmer_long::SVKmerLong, sv_kmerizer::SVKmerizer};
    let invalid = |message: String| Failure(3, format!("java.lang.IllegalArgumentException: {message}"));
    let path = kmersFilePath.ok_or_else(|| invalid("provided path for file containing kmers is null".into()))?;
    if kSize <= 0 {
        return Err(invalid(format!("provided k-size is non positive: {kSize}")));
    }
    let (input, length) = openKmerFile(path)?;
    let mut kmers = HopscotchSetSpark::new((length as i64 / i64::from(kSize.wrapping_add(1))) as i32);
    forEachKmerLine(input, || gatk(format!("Unable to read kmers from {path}")), |line| {
        let len = if line.is_ascii() { line.len() } else { line.encode_utf16().count() };
        if len != kSize as usize {
            return Err(gatk(format!(
                "SVKmer kill set contains a line of length {len} but we were expecting K = {kSize}"
            )));
        }
        let seed = SVKmerLong::new(kSize).map_err(|e| invalid(e.into()))?;
        let kmer = if line.is_ascii() {
            SVKmerizer::new(line.as_bytes(), kSize, 1, seed).next()
        } else {
            SVKmerizer::fromUtf16(&line.encode_utf16().collect::<Vec<_>>(), kSize, 1, seed).next()
        };
        let kmer = kmer.ok_or_else(|| gatk(format!("Unable to kmerize the kmer kill set string '{line}'.")))?;
        kmers.add(kmer)?;
        Ok(())
    })?;
    Ok(kmers)
}

pub fn writeKmersFile<K: crate::sv_kmer::SVKmer>(
    kmersFilePath: &str,
    kSize: i32,
    kmers: impl IntoIterator<Item = K>,
) -> HtsResult<()> {
    use std::io::{BufWriter, Write};
    if kmersFilePath.starts_with("gs://") || kmersFilePath.starts_with("hdfs://") {
        return Err(Failure(69, "A local k-mer output file is required.".into()));
    }
    let file = std::fs::File::create(kmersFilePath).map_err(|e| {
        let message = e.to_string();
        let reason = message.split(" (os error ").next().unwrap_or(&message);
        Failure(2, format!(
            "{CREATE_FILE_ERROR}Could not create file at path:{kmersFilePath} due to {kmersFilePath} ({reason})"
        ))
    })?;
    let fail = |_| gatk(format!("Unable to write kmers to {kmersFilePath}"));
    let mut output = BufWriter::new(file);
    for kmer in kmers {
        writeln!(output, "{}", kmer.toString(kSize)).map_err(fail)?;
    }
    output.flush().map_err(fail)
}
