//! Ordered reference records for the local execution of Spark SV tools.
#![allow(non_snake_case)]

use crate::{
    failure::{DetailedFailure, Failure, HtsResult},
    reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

/// Local equivalent of the partitions created by JavaSparkContext.parallelize.
/// Each partition borrows a contiguous range of the original records.
#[derive(Debug)]
pub struct ReferenceBasesRDD {
    sequenceChunks: Vec<Vec<u8>>,
    numPartitions: usize,
}

impl ReferenceBasesRDD {
    pub fn getNumPartitions(&self) -> usize {
        self.numPartitions
    }

    pub fn collect(&self) -> &[Vec<u8>] {
        &self.sequenceChunks
    }

    pub fn partitions(&self) -> impl ExactSizeIterator<Item = &[Vec<u8>]> {
        // ParallelCollectionRDD.slice uses floor(i * length / numSlices).
        // Even a first partition containing no records is significant.
        let length = self.sequenceChunks.len() as u64;
        let count = self.numPartitions as u64;
        let boundary = move |i: usize| (i as u64 * length / count) as usize;
        (0..self.numPartitions).map(move |i| &self.sequenceChunks[boundary(i)..boundary(i + 1)])
    }
}

fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

/// Fetch each contig once, retaining the final overlapping record even when
/// it is shorter than kSize. A ReferenceMultiSparkSource selects FASTA or 2bit.
pub fn getReferenceBasesRDD(
    kSize: i32,
    reference: &impl ReferenceSparkSource,
    dict: Option<&SAMSequenceDictionary>,
    refRecordLen: i32,
    refRecordsPerPartition: i32,
) -> HtsResult<ReferenceBasesRDD> {
    let dict = dict.ok_or_else(|| invalid("provided dictionary is null"))?;
    if kSize == 0 {
        return Err(invalid("provided kmer size is zero"));
    }
    if refRecordLen <= 0 {
        return Err(invalid(format!(
            "provided ref record length is non positive + {refRecordLen}"
        )));
    }
    if refRecordsPerPartition <= 0 {
        return Err(invalid(format!(
            "provided ref record per partition is non positive + {refRecordsPerPartition}"
        )));
    }

    let effectiveRecLen = refRecordLen.wrapping_sub(kSize).wrapping_add(1);
    let mut sequenceChunks = Vec::new();
    for rec in dict.getSequences() {
        let seqLen = rec.getSequenceLength();
        let interval = SimpleInterval::new(rec.getSequenceName(), 1, seqLen)
            .map_err(|e| Failure(3, e.to_string()))?;
        let sequence = reference.getReferenceBases(&interval).map_err(|error| {
            if error.1.starts_with("java.io.IOException:") {
                DetailedFailure(
                    3,
                    format!(
                        "org.broadinstitute.hellbender.exceptions.GATKException: Can't get reference sequence bases for {interval}"
                    ),
                    Some(error.1),
                )
            } else {
                error
            }
        })?;
        let bases = sequence.getBases();
        if effectiveRecLen == 0 {
            // After the first successful contig fetch, the original loop
            // repeatedly copies the same bytes until it exhausts the heap.
            // Report Main.mainEntry's OutOfMemoryError status without growing
            // the collection or masking a preceding input failure.
            return Err(Failure(137, "java.lang.OutOfMemoryError: Java heap space".into()));
        }
        let mut start = 0_i32;
        while start < seqLen {
            let end = start.wrapping_add(refRecordLen).min(seqLen);
            let length = end.wrapping_sub(start);
            if length < 0 {
                return Err(invalid(format!("{start} > {end}")));
            }
            let Some(tail) = bases.get(start as usize..) else {
                let reason = if start < 0 {
                    format!("source index {start} out of bounds for byte[{}]", bases.len())
                } else {
                    format!("length {} is negative", bases.len() as i32 - start)
                };
                return Err(Failure(
                    3,
                    format!("java.lang.ArrayIndexOutOfBoundsException: arraycopy: {reason}"),
                ));
            };
            // Arrays.copyOfRange pads the tail if a 2bit source crops the interval.
            let length = length as usize;
            let mut chunk = Vec::with_capacity(length);
            chunk.extend_from_slice(&tail[..tail.len().min(length)]);
            chunk.resize(length, 0);
            sequenceChunks.push(chunk);
            start = start.wrapping_add(effectiveRecLen);
        }
    }
    let numPartitions = sequenceChunks.len() / refRecordsPerPartition as usize + 1;
    Ok(ReferenceBasesRDD {
        sequenceChunks,
        numPartitions,
    })
}
