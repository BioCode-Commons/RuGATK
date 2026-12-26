//! Local BAM shard helpers from GATK 4.7.0.0 SparkUtils.java.
#![allow(non_snake_case)]
#[path = "SparkUtils/sort.rs"]
mod sort;
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::writer_error,
};
use ruhtsjdk::htsjdk::samtools::{
    util::BlockCompressedStreamConstants, BAMFileWriter, SAMFileHeader,
};
pub(crate) use sort::{sortUsingElementsAsKeys, sortUsingPartitionedElementsAsKeys};
use std::{
    fs::File,
    io::{self, Read, Write},
    path::Path,
};

/// Copy complete BGZF members without decoding or re-encoding their reads.
pub fn convertHeaderlessHadoopBamShardToBam(
    bamShard: &Path,
    header: &SAMFileHeader,
    destination: &Path,
) -> HtsResult<()> {
    let failure = |_: io::Error| {
        let absolute = std::env::current_dir()
            .unwrap_or_default()
            .join(destination);
        Failure(2, format!("Error writing to {}", absolute.display()))
    };
    let mut outStream = File::create(destination).map_err(failure)?;
    writeBAMHeaderToStream(header, &mut outStream)?;
    let input = File::open(bamShard).map_err(failure)?;
    let metadata = input.metadata().map_err(failure)?;
    let limit = if metadata.is_file() {
        metadata.len()
    } else {
        u64::MAX
    };
    // A file copy must not follow a growing output alias indefinitely.
    io::copy(&mut input.take(limit), &mut outStream).map_err(failure)?;
    outStream
        .write_all(&BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK)
        .map_err(failure)
}

fn writeBAMHeaderToStream(header: &SAMFileHeader, output: &mut File) -> HtsResult<()> {
    // HTSJDK serializes text with the header's version, writes the sequence
    // dictionary and flushes the block without writing a terminator.
    BAMFileWriter::writeHeader(output, header).map_err(writer_error)
}
