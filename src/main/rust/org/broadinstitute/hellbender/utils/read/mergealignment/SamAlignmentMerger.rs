//! Merge independent or combined alignment streams with the original sequencing records.
#![allow(non_snake_case)]
use crate::{
    abstract_alignment_merger::AbstractAlignmentMerger,
    failure::HtsResult,
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{
    CigarOperator, SAMFileHeader, SAMRecord, SAMRecordQueryNameComparator,
};
pub struct SamAlignmentMerger {
    pub merger: AbstractAlignmentMerger,
    maxGaps: i32,
    forceSort: bool,
}
impl SamAlignmentMerger {
    pub fn new(merger: AbstractAlignmentMerger, maxGaps: i32) -> Self {
        Self {
            merger,
            maxGaps,
            forceSort: false,
        }
    }
    pub fn ignoreAlignment(&self, sam: &SAMRecord) -> HtsResult<bool> {
        if self.maxGaps == -1 {
            return Ok(false);
        }
        // Count each insertion or deletion as a single gap, regardless of length.
        let mut gaps = 0_i32;
        for el in sam.getCigar().map_err(sam_error)?.getCigarElements() {
            if matches!(el.getOperator(), CigarOperator::I | CigarOperator::D) {
                gaps += 1;
                if gaps > self.maxGaps {
                    return Ok(true);
                }
            }
        }
        Ok(gaps > self.maxGaps)
    }
}
struct SuffixTrimingSamRecordIterator<I> {
    underlyingIterator: I,
    suffixToTrim: &'static str,
}
impl<I: Iterator<Item = HtsResult<SAMRecord>>> Iterator for SuffixTrimingSamRecordIterator<I> {
    type Item = HtsResult<SAMRecord>;
    fn next(&mut self) -> Option<Self::Item> {
        let mut rec = match self.underlyingIterator.next()? {
            Ok(rec) => rec,
            Err(err) => return Some(Err(err)),
        };
        let Some(name) = rec.getReadName() else {
            return Some(Err(exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.endsWith(String)\" because \"readName\" is null",
            )));
        };
        if let Some(short) = name.strip_suffix(self.suffixToTrim) {
            let trimmed = short.to_owned();
            rec.setReadName(trimmed.as_str());
        }
        Some(Ok(rec))
    }
}
/// The inputs are the merged alignment streams for each end of a template.
/// Each stream has a single record of lookahead.
pub struct SeparateEndAlignmentIterator<I, J> {
    read1Iterator: SuffixTrimingSamRecordIterator<I>,
    read2Iterator: SuffixTrimingSamRecordIterator<J>,
    first: Option<SAMRecord>,
    second: Option<SAMRecord>,
    header: Arc<SAMFileHeader>,
}
impl<I: Iterator<Item = HtsResult<SAMRecord>>, J: Iterator<Item = HtsResult<SAMRecord>>>
    SeparateEndAlignmentIterator<I, J>
{
    pub fn new(read1: I, read2: J, header: impl Into<Arc<SAMFileHeader>>) -> HtsResult<Self> {
        let mut read1Iterator = SuffixTrimingSamRecordIterator {
            underlyingIterator: read1,
            suffixToTrim: "/1",
        };
        let mut read2Iterator = SuffixTrimingSamRecordIterator {
            underlyingIterator: read2,
            suffixToTrim: "/2",
        };
        let first = read1Iterator.next().transpose()?;
        let second = read2Iterator.next().transpose()?;
        Ok(Self {
            read1Iterator,
            read2Iterator,
            first,
            second,
            header: header.into(),
        })
    }
    pub fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn hasNext(&self) -> bool {
        self.first.is_some() || self.second.is_some()
    }
    pub fn remove(&self) -> HtsResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "remove() not supported",
        ))
    }
    fn setPairFlags(sam: &mut SAMRecord, firstOfPair: bool) {
        sam.setReadPairedFlag(true);
        sam.setFirstOfPairFlag(firstOfPair);
        sam.setSecondOfPairFlag(!firstOfPair);
    }
}
impl<I: Iterator<Item = HtsResult<SAMRecord>>, J: Iterator<Item = HtsResult<SAMRecord>>> Iterator
    for SeparateEndAlignmentIterator<I, J>
{
    type Item = HtsResult<SAMRecord>;
    fn next(&mut self) -> Option<Self::Item> {
        let first = match (&self.first, &self.second) {
            (None, None) => return None,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (Some(a), Some(b)) => {
                SAMRecordQueryNameComparator::compareReadNames(
                    a.getReadName().unwrap(),
                    b.getReadName().unwrap(),
                ) <= 0
            }
        };
        let (rec, advance) = if first {
            (&mut self.first, self.read1Iterator.next())
        } else {
            (&mut self.second, self.read2Iterator.next())
        };
        let mut out = rec.take()?;
        *rec = match advance.transpose() {
            Ok(next) => next,
            Err(err) => return Some(Err(err)),
        };
        Self::setPairFlags(&mut out, first);
        Some(Ok(out))
    }
}

use crate::{
    abstract_alignment_merger::{compare, sortError, AlignmentOutput, MAX_RECORDS_IN_RAM},
    failure::Failure,
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
    queryname_sam::reader_error,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileWalker,
    util::{IOUtil, SortingCollection},
    BAMRecordCodec, FactorySamReader, MergingSamRecordIterator, SAMProgramRecord, SAMUtils,
    SamFileHeaderMerger, SamMergeError, SamReader, SamReaderFactory, SortOrder,
};
use std::{cell::RefCell, path::Path, sync::Arc};

/// File inputs for one alignment merge. A combined stream takes precedence
/// over the two separate lists, in the same order as SamAlignmentMerger.
pub struct AlignmentFiles<'a> {
    pub unmappedBamFile: &'a Path,
    pub targetBamFile: &'a Path,
    pub referenceFasta: &'a Path,
    pub programRecord: Option<&'a SAMProgramRecord>,
    pub bisulfiteSequence: bool,
    pub alignedReadsOnly: bool,
    pub alignedSamFile: &'a [&'a Path],
    pub read1AlignedSamFile: &'a [&'a Path],
    pub read2AlignedSamFile: &'a [&'a Path],
    pub sortOrder: Option<SortOrder>,
}
type Records<'a> = Box<dyn Iterator<Item = HtsResult<SAMRecord>> + 'a>;
fn mergeError(e: SamMergeError) -> Failure {
    exception(e.className(), e)
}
fn currentHeader<'a>(reader: &'a FactorySamReader<'static>) -> HtsResult<&'a SAMFileHeader> {
    SamReader::getFileHeader(reader)
        .ok_or_else(|| exception("java.lang.IllegalStateException", "File reader is closed"))
}
fn getMergedStream<'a>(
    merger: &'a SamFileHeaderMerger,
    readers: &'a mut [FactorySamReader<'static>],
) -> HtsResult<Records<'a>> {
    let it = MergingSamRecordIterator::fromReaders(merger, readers, true).map_err(mergeError)?;
    Ok(Box::new(it.map(|v| v.map_err(mergeError))))
}

impl SamAlignmentMerger {
    pub fn getForceSort(&self) -> bool {
        self.forceSort
    }
    pub fn mergeAlignment(
        &mut self,
        files: &AlignmentFiles<'_>,
        selection: &mut dyn PrimaryAlignmentSelectionStrategy,
    ) -> HtsResult<()> {
        IOUtil::assertFileIsReadable(files.unmappedBamFile)
            .map_err(|e| exception(e.className(), e))?;
        IOUtil::assertFileIsWritable(files.targetBamFile)
            .map_err(|e| exception(e.className(), e))?;
        IOUtil::assertFileIsReadable(files.referenceFasta)
            .map_err(|e| exception(e.className(), e))?;
        let mut reference = Self::resetRefSeqFileWalker(files.referenceFasta)?;
        let separated = files.alignedSamFile.is_empty();
        let inputs = if separated {
            if files.read1AlignedSamFile.is_empty() || files.read2AlignedSamFile.is_empty() {
                return Err(exception("java.lang.IllegalArgumentException","Either alignedSamFile or BOTH of read1AlignedSamFile and read2AlignedSamFile must be specified."));
            }
            [files.read1AlignedSamFile, files.read2AlignedSamFile]
        } else {
            [files.alignedSamFile, &[][..]]
        };
        for path in inputs.into_iter().flatten() {
            IOUtil::assertFileIsReadable(path).map_err(|e| exception(e.className(), e))?;
        }
        let mut pg = files.programRecord.cloned();
        self.forceSort = false;
        let mut outcome = self.mergeOnce(files, inputs, &mut reference, &mut pg, selection);
        // Only an IllegalStateException triggers the retry. Keep the current
        // primary-selection state and the selected program across both passes.
        if outcome
            .as_ref()
            .is_err_and(|e| e.1.starts_with("java.lang.IllegalStateException:"))
        {
            self.forceSort = true;
            reference = Self::resetRefSeqFileWalker(files.referenceFasta)?;
            outcome = self.mergeOnce(files, inputs, &mut reference, &mut pg, selection);
        }
        outcome?;
        reference
            .close()
            .map_err(|e| exception("java.io.IOException", e))?;
        Ok(())
    }
    fn resetRefSeqFileWalker(path: &Path) -> HtsResult<ReferenceSequenceFileWalker<'static>> {
        let source = ReferenceSequenceFileWalker::fromPath(path)
            .map_err(|e| exception(e.getClassName(), e))?;
        if source.getSequenceDictionary().is_none() {
            return Err(exception("org.broadinstitute.hellbender.exceptions.UserException",format!("No sequence dictionary found for {}.  Use CreateSequenceDictionary.jar to create a sequence dictionary.",std::path::absolute(path).unwrap_or_else(|_|path.into()).display())));
        }
        Ok(source)
    }
    fn mergeOnce(
        &self,
        files: &AlignmentFiles<'_>,
        inputs: [&[&Path]; 2],
        reference: &mut ReferenceSequenceFileWalker<'static>,
        pg: &mut Option<SAMProgramRecord>,
        selection: &mut dyn PrimaryAlignmentSelectionStrategy,
    ) -> HtsResult<()> {
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .referenceSequence(files.referenceFasta)
            .map_err(|e| exception(e.className(), e))?;
        let mut unmapped = factory
            .open(files.unmappedBamFile)
            .map_err(|e| exception(e.className(), e))?;
        let original = match unmapped.getSharedFileHeader() {
            Some(h) => h,
            None => Arc::new(
                currentHeader(&unmapped)?
                    .tryClone()
                    .map_err(|e| exception("htsjdk.samtools.SAMException", e))?,
            ),
        };
        let unmappedIterator = unmapped
            .iterator()
            .map_err(reader_error)?
            .map(|v| v.map_err(reader_error));
        let separate = files.alignedSamFile.is_empty();
        let mut readers = Vec::with_capacity(inputs[0].len() + inputs[1].len());
        for f in inputs.into_iter().flatten() {
            let reader = factory.open(f).map_err(|e| exception(e.className(), e))?;
            if !separate && pg.is_none() {
                if let [one] = currentHeader(&reader)?.getProgramRecords() {
                    *pg = Some(one.clone())
                }
            }
            readers.push(reader);
        }
        let order = if separate {
            SortOrder::coordinate
        } else {
            SortOrder::queryname
        };
        let merger =
            SamFileHeaderMerger::fromReaders(&readers, order, false).map_err(mergeError)?;
        if separate && pg.is_none() {
            if let [one] = merger.getMergedHeader().getProgramRecords() {
                *pg = Some(one.clone())
            }
        }
        let mut header = SAMFileHeader::new();
        header.setSortOrder(SortOrder::coordinate);
        header.setSequenceDictionary(reference.getSequenceDictionary().unwrap().clone());
        header.setReadGroups(original.getReadGroups().iter().cloned());
        if let Some(program) = pg {
            SAMUtils::chainSAMProgramRecord(&header, program)
                .map_err(|e| exception(e.className(), e))?;
            header
                .addProgramRecord(program.clone())
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
        }
        let mergingIterator: Records<'_> = if separate {
            let (one, two) = readers.split_at_mut(inputs[0].len());
            Box::new(SeparateEndAlignmentIterator::new(
                getMergedStream(&merger, one)?,
                getMergedStream(&merger, two)?,
                merger.sharedHeader(),
            )?)
        } else {
            getMergedStream(&merger, &mut readers)?
        };
        let output = AlignmentOutput {
            header,
            programRecord: pg.as_ref(),
            bisulfiteSequence: files.bisulfiteSequence,
            alignedReadsOnly: files.alignedReadsOnly,
            sortOrder: files.sortOrder.unwrap_or(SortOrder::coordinate),
            targetBamFile: files.targetBamFile,
            referenceFasta: files.referenceFasta,
            refSeq: reference,
        };
        let run = |ordered: Records<'_>| {
            let aligned = ordered.filter_map(|r| match r {
                Ok(rec) => match self.ignoreAlignment(&rec) {
                    Ok(true) => None,
                    Ok(false) => Some(Ok(rec)),
                    Err(e) => Some(Err(e)),
                },
                Err(e) => Some(Err(e)),
            });
            self.merger
                .mergeAlignment(unmappedIterator, aligned, selection, output, &original)
        };
        if !self.forceSort {
            return run(mergingIterator);
        }
        // Sort all records before filtering. The rejected records are visible
        // to the comparator in the upstream retry as well.
        let issue = RefCell::new(None);
        let mut sorter = SortingCollection::newInstance(
            BAMRecordCodec::new(merger.sharedHeader()),
            |a: &SAMRecord, b: &SAMRecord| {
                compare(&SAMRecordQueryNameComparator::new(), a, b, &issue)
            },
            MAX_RECORDS_IN_RAM as i32,
        )
        .map_err(sortError)?
        .withJava17RunSort();
        for r in mergingIterator {
            sorter.add(r?).map_err(sortError)?;
        }
        let sorted = sorter.iterator().map_err(sortError)?;
        if let Some(err) = issue.take() {
            return Err(err);
        }
        let outcome = run(Box::new(sorted.map(|v| {
            if let Some(err) = issue.take() {
                Err(err)
            } else {
                v.map_err(sortError)
            }
        })));
        sorter.cleanup();
        outcome
    }
}
