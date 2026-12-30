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

/// Write the caller's complete ordered collection, one canonical k-mer per line.
pub fn writeKmersFile<K: crate::sv_kmer::SVKmer>(path: &str, kSize: i32, kmers: impl IntoIterator<Item=K>) -> HtsResult<()> {
    use std::io::{BufWriter, Write};
    let file = crate::bucket_utils_native::createFile(path)?;
    let mut out = BufWriter::new(file);
    let error = |e: std::io::Error| gatk(format!("Unable to write kmers to {path}: {e}"));
    for kmer in kmers { writeln!(out, "{}", kmer.toString(kSize)).map_err(error)?; }
    out.flush().map_err(error)?;
    let file = out.into_inner().map_err(|e| error(e.into_error()))?;
    crate::bucket_utils_native::closeFile(file).map_err(error)
}
