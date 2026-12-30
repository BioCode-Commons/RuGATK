//! Reference chunks and original contiguous Spark partition boundaries.
#![allow(non_snake_case)]
use crate::{failure::{Failure, HtsResult}, reference_spark_source::ReferenceSparkSource,
    simple_interval::SimpleInterval};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

pub struct ReferenceBasesRDD { pub records: Vec<Vec<u8>>, pub partitions: usize }
impl ReferenceBasesRDD {
    pub fn partition(&self, index: usize) -> &[Vec<u8>] {
        let start = index * self.records.len() / self.partitions;
        let end = (index + 1) * self.records.len() / self.partitions;
        &self.records[start..end]
    }
}
fn argument(ok: bool, message: impl Into<String>) -> HtsResult<()> {
    if ok { Ok(()) } else { Err(Failure(3, format!("java.lang.IllegalArgumentException: {}", message.into()))) }
}
pub fn getReferenceBasesRDD(kSize: i32, reference: &impl ReferenceSparkSource,
    dictionary: &SAMSequenceDictionary, refRecordLen: i32, refRecordsPerPartition: i32,
) -> HtsResult<ReferenceBasesRDD> {
    argument(kSize != 0, "provided kmer size is zero")?;
    argument(refRecordLen > 0, format!("provided ref record length is non positive + {refRecordLen}"))?;
    argument(refRecordsPerPartition > 0, format!("provided ref record per partition is non positive + {refRecordsPerPartition}"))?;
    let advance = refRecordLen.wrapping_sub(kSize).wrapping_add(1);
    // The upstream non-progressing loop must not become an unbounded allocation.
    argument(advance > 0, "reference chunk advance must be positive")?;
    let mut records = Vec::new();
    for record in dictionary.getSequences() {
        let name = record.getSequenceName().ok_or("Reference sequence has no name")?;
        let length = record.getSequenceLength();
        let interval = SimpleInterval::new(Some(name), 1, length)
            .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
        let fetched = reference.getReferenceBases(&interval)?;
        let bases = fetched.getBases();
        for start in (0..length as usize).step_by(advance as usize) {
            let end = (start + refRecordLen as usize).min(length as usize);
            let mut chunk = vec![0; end - start];
            if start < bases.len() {
                let actualEnd = end.min(bases.len());
                chunk[..actualEnd - start].copy_from_slice(&bases[start..actualEnd]);
            }
            records.push(chunk);
        }
    }
    let partitions = records.len() / refRecordsPerPartition as usize + 1;
    Ok(ReferenceBasesRDD { records, partitions })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn contiguous_partition_boundaries_include_empty_slices() {
        let rdd = ReferenceBasesRDD { records: vec![vec![1], vec![2]], partitions: 4 };
        assert!(rdd.partition(0).is_empty()); assert_eq!(rdd.partition(1), &[vec![1]]);
        assert!(rdd.partition(2).is_empty()); assert_eq!(rdd.partition(3), &[vec![2]]);
    }
}
