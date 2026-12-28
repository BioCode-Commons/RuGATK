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
    convertHeaderlessHadoopBamShardToBamWithInput(Some(bamShard), header, destination)
}

/// FileUtils.copyFile consumes the input File only after the BAM header
/// has been flushed to the destination.
pub(crate) fn convertHeaderlessHadoopBamShardToBamWithInput(
    bamShard: Option<&Path>,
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
    let bamShard = bamShard.ok_or_else(|| Failure(3,
        r#"java.lang.NullPointerException: Cannot invoke "java.io.File.toPath()" because "input" is null"#.into(),
    ))?;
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

/// Streaming equivalent of SparkUtils.putReadsWithTheSameNameInTheSamePartition.
/// Only the first name of each physical partition needs to be retained.
/// Empty partitions keep their index.
#[derive(Default)]
pub(crate) struct QueryGroupedPartitions {
    current: usize,
    firstName: Option<String>,
    destination: usize,
    leading: bool,
}
impl QueryGroupedPartitions {
    pub(crate) fn putReadsWithTheSameNameInTheSamePartition(
        &mut self,
        partition: usize,
        name: Option<&str>,
    ) -> usize {
        if partition == 0 {
            return 0;
        }
        if self.current != partition {
            if self.current == 0 || self.firstName.as_deref() != name {
                self.destination = partition - 1;
                self.firstName = name.map(str::to_owned);
            }
            self.current = partition;
            self.leading = true;
        } else if self.leading && self.firstName.as_deref() != name {
            self.leading = false;
        }
        if self.leading {
            self.destination
        } else {
            partition
        }
    }
}
