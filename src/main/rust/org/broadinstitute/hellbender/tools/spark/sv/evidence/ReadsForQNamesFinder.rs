//! Select primary lines by template name, grouping by ascending interval ID.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hopscotch_unique_multi_map_spark::HopscotchUniqueMultiMapSpark,
    qname_and_interval::QNameAndInterval,
    sv_fastq_utils::FastqRead,
    sv_read_filter::SVReadFilter,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use std::sync::Arc;

pub struct ReadsForQNamesFinder {
    fastQRecords: Vec<(i32, Vec<Arc<FastqRead>>)>,
}

impl ReadsForQNamesFinder {
    pub fn new<E: std::fmt::Display>(
        qNamesMultiMap: &HopscotchUniqueMultiMapSpark<QNameAndInterval>,
        nIntervals: i32,
        includeMappingLocation: bool,
        unfilteredReadItr: impl IntoIterator<Item=Result<SAMRecord,E>>,
    ) -> HtsResult<Self> {
        if nIntervals == 0 {
            return Err(Failure(3,"java.lang.ArithmeticException: / by zero".into()));
        }
        if nIntervals < 0 {
            return Err(Failure(3,format!("java.lang.NegativeArraySizeException: {nIntervals}")));
        }
        let nReadsPerInterval = 2i32.wrapping_mul(qNamesMultiMap.size() as i32) / nIntervals;
        let mut intervalReads: Vec<Option<Vec<Arc<FastqRead>>>> =
            vec![None; nIntervals as usize];
        for next in unfilteredReadItr {
            let read = next.map_err(|e| Failure(3,e.to_string()))?;
            if !SVReadFilter::isPrimaryLine(&read) {
                continue;
            }
            let Some(name) = read.getReadName() else { continue };
            let mut names = qNamesMultiMap.findEach(name).peekable();
            if names.peek().is_none() {
                continue;
            }
            // The same record may contribute to more than one interval.
            // Construct the sequence, qualities and mapping description once.
            let fastqRead = Arc::new(FastqRead::new(&read,includeMappingLocation)?);
            for pair in names {
                let id = pair.getIntervalId();
                let reads = intervalReads.get_mut(id as usize).ok_or_else(|| Failure(
                    3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {id} out of bounds for length {nIntervals}")
                ))?;
                if nReadsPerInterval < 0 {
                    return Err(Failure(3,format!(
                        "java.lang.IllegalArgumentException: Illegal Capacity: {nReadsPerInterval}"
                    )));
                }
                reads.get_or_insert_with(|| Vec::with_capacity(nReadsPerInterval as usize))
                    .push(fastqRead.clone());
            }
        }
        let fastQRecords = intervalReads.into_iter().enumerate()
            .filter_map(|(i, list)| list.map(|reads| (i as i32, reads))).collect();
        Ok(Self {fastQRecords})
    }

    pub fn iterator(&self) -> impl Iterator<Item=(i32,&[Arc<FastqRead>])> {
        self.fastQRecords.iter().map(|(id,reads)| (*id,reads.as_slice()))
    }
}
