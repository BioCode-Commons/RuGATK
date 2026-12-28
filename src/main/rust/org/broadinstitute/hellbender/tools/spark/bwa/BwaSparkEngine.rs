//! Local partition operations for GATK 4.7.0.0 BwaSparkEngine.
//! Image distribution is outside the local executor. The caller supplies
//! a trusted, already resolved BwaMemIndex and manages the shared cache.
#![allow(non_snake_case)]
use crate::{
    bwa_mem_aligner::BwaMemAligner,
    bwa_mem_alignment_utils::{applyAlignment, createSATags},
    bwa_mem_index_cache::BwaMemIndex,
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMSequenceDictionary, SAMTagValue, SortOrder,
};
use std::sync::Arc;

pub struct BwaSparkEngine {
    index: Arc<BwaMemIndex>,
    broadcastHeader: Arc<SAMFileHeader>,
    workers: usize,
}
impl BwaSparkEngine {
    pub fn new(
        index: Arc<BwaMemIndex>,
        inputHeader: Arc<SAMFileHeader>,
        refDictionary: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        let header = Self::prepareHeader(inputHeader, refDictionary)?;
        Ok(Self::fromBroadcast(index, header, 1))
    }

    pub(super) fn fromBroadcast(
        index: Arc<BwaMemIndex>,
        broadcastHeader: Arc<SAMFileHeader>,
        workers: usize,
    ) -> Self {
        let available = std::thread::available_parallelism().map_or(1, usize::from);
        Self { index, broadcastHeader, workers: workers.clamp(1, available) }
    }

    /// Spark broadcasts the header on the driver before the read aligner
    /// on the worker opens the index for its partition.
    pub(super) fn prepareHeader(
        mut inputHeader: Arc<SAMFileHeader>,
        refDictionary: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Arc<SAMFileHeader>> {
        if inputHeader.getSequenceDictionary().isEmpty() {
            let dictionary = refDictionary.ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Null object is not allowed here.",
                )
            })?;
            let mut copy = inputHeader
                .tryClone()
                .map_err(|e| exception(e.className(), e))?;
            copy.setSequenceDictionary(dictionary.clone());
            inputHeader = Arc::new(copy);
        }
        Ok(inputHeader)
    }
    pub fn getHeader(&self) -> &Arc<SAMFileHeader> {
        &self.broadcastHeader
    }

    pub fn alignPaired<'a>(
        &self,
        unalignedReads: impl IntoIterator<Item = &'a SAMRecord>,
    ) -> HtsResult<Vec<SAMRecord>> {
        self.align(unalignedReads, true)
    }
    pub fn alignUnpaired<'a>(
        &self,
        unalignedReads: impl IntoIterator<Item = &'a SAMRecord>,
    ) -> HtsResult<Vec<SAMRecord>> {
        self.align(unalignedReads, false)
    }
    /// Exactly one Spark partition per call. Splitting it changes BWA's
    /// paired-end insert-size estimation, so do not repartition internally.
    pub fn align<'a>(
        &self,
        unalignedReads: impl IntoIterator<Item = &'a SAMRecord>,
        pairedAlignment: bool,
    ) -> HtsResult<Vec<SAMRecord>> {
        ReadAligner::new(&self.index, self.getHeader(), pairedAlignment)?.apply(unalignedReads, self.workers)
    }
}

struct ReadAligner<'a> {
    bwaMemIndex: &'a BwaMemIndex,
    readsHeader: &'a Arc<SAMFileHeader>,
    alignsPairs: bool,
}
impl<'a> ReadAligner<'a> {
    fn new(
        bwaMemIndex: &'a BwaMemIndex,
        readsHeader: &'a Arc<SAMFileHeader>,
        alignsPairs: bool,
    ) -> HtsResult<Self> {
        if alignsPairs && readsHeader.getSortOrder() != SortOrder::queryname {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.UserException",
                "Input must be queryname sorted unless you use single-ended alignment mode.",
            ));
        }
        Ok(Self {
            bwaMemIndex,
            readsHeader,
            alignsPairs,
        })
    }
    fn apply<'r>(
        &self,
        readItr: impl IntoIterator<Item = &'r SAMRecord>,
        workers: usize,
    ) -> HtsResult<Vec<SAMRecord>> {
        let inputReads: Vec<_> = readItr.into_iter().collect();
        if self.alignsPairs {
            const ERROR: &str = "org.broadinstitute.hellbender.exceptions.GATKException";
            if inputReads.len() & 1 != 0 {
                return Err(exception(ERROR,"We're supposed to be aligning paired reads, but there are an odd number of them."));
            }
            for pair in inputReads.chunks_exact(2) {
                let first = pair[0].getReadName();
                let second = pair[1].getReadName();
                if first != second {
                    return Err(exception(
                        ERROR,
                        format!(
                            "Read pair has varying template name: {} .vs {}",
                            first.unwrap_or("null"),
                            second.unwrap_or("null")
                        ),
                    ));
                }
            }
        }
        if inputReads.is_empty() {
            return Ok(Vec::new());
        }

        let seqs: Vec<_> = inputReads
            .iter()
            .map(|r| r.getReadBases().unwrap_or_default())
            .collect();
        let mut aligner = BwaMemAligner::new(self.bwaMemIndex)?;
        // The pinned library has process-wide formatter state. Keep one
        // native alignment call live, with the local worker budget applied
        // inside that call. Never repartition the batch to obtain parallelism.
        if workers > 1 {
            aligner.setNThreadsOption(workers.min(inputReads.len()));
        }
        if self.alignsPairs {
            aligner.alignPairs();
        }
        let allAlignments = aligner.alignSeqs(&seqs)?;
        if allAlignments.len() != inputReads.len() {
            return Err(Failure(
                69,
                "BWA result count differs from input read count".into(),
            ));
        }
        let refNames = self.bwaMemIndex.getReferenceContigNames();
        let mut outputReads = Vec::with_capacity(allAlignments.iter().map(Vec::len).sum());
        for ((originalRead, bases), row) in inputReads.into_iter().zip(seqs).zip(allAlignments) {
            let readName = originalRead.getReadName().unwrap_or("*");
            let quals = originalRead.getBaseQualities().unwrap_or_default();
            let readGroup = originalRead
                .getStringAttribute("RG")
                .map_err(|e| exception(e.className(), e))?;
            let alignments: Vec<_> = row.iter().map(|item| item.asAlignment()).collect();
            let mut saTagMap = createSATags(&alignments, refNames)?;
            for (i, alignment) in alignments.iter().enumerate() {
                let mut rec = applyAlignment(
                    readName,
                    bases,
                    Some(quals),
                    readGroup.as_deref(),
                    alignment,
                    refNames,
                    self.readsHeader,
                    false,
                    true,
                )?;
                rec.setHeaderStrict(None).map_err(sam_error)?;
                if let Some(tag) = saTagMap.remove(&i) {
                    rec.setAttribute(i16::from_le_bytes(*b"SA"), Some(SAMTagValue::String(tag)))
                        .map_err(|e| exception(e.className(), e))?;
                }
                outputReads.push(rec);
            }
        }
        Ok(outputReads)
    }
}
