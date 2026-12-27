//! Transfer alignment information to the original sequencing records.
//! Join templates by query name and emit coordinate-sorted records with recalculated tags.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
};
use ruhtsjdk::htsjdk::samtools::{
    util::CigarUtil, Cigar, CigarOperator, PairOrientation, SAMFileHeader, SAMRecord, SAMTag,
    SAMTagValue, SAMUtils, SamPairUtil,
};
pub const MAX_RECORDS_IN_RAM: usize = 500000;
pub struct AbstractAlignmentMerger {
    clipAdapters: bool,
    attributesToRetain: Vec<String>,
    attributesToRemove: Vec<String>,
    read1BasesTrimmed: Option<i32>,
    read2BasesTrimmed: Option<i32>,
    expectedOrientations: Vec<PairOrientation>,
    clipOverlappingReads: bool,
    keepAlignerProperPairFlags: bool,
    addMateCigar: bool,
    includeSecondaryAlignments: bool,
}

fn cigar_error(s: String) -> Failure {
    let kind = if s.starts_with("Index ") {
        "java.lang.IndexOutOfBoundsException"
    } else {
        "java.lang.IllegalArgumentException"
    };
    exception(kind, s)
}
impl AbstractAlignmentMerger {
    pub fn new(
        clipAdapters: bool,
        mut attributesToRetain: Vec<String>,
        attributesToRemove: Vec<String>,
        read1BasesTrimmed: Option<i32>,
        read2BasesTrimmed: Option<i32>,
        expectedOrientations: Vec<PairOrientation>,
        addMateCigar: bool,
    ) -> Self {
        attributesToRetain.retain(|a| !attributesToRemove.contains(a));
        Self {
            clipAdapters,
            attributesToRetain,
            attributesToRemove,
            read1BasesTrimmed,
            read2BasesTrimmed,
            expectedOrientations,
            clipOverlappingReads: true,
            keepAlignerProperPairFlags: false,
            addMateCigar,
            includeSecondaryAlignments: true,
        }
    }
    pub fn isClipOverlappingReads(&self) -> bool {
        self.clipOverlappingReads
    }
    pub fn setClipOverlappingReads(&mut self, value: bool) {
        self.clipOverlappingReads = value
    }
    pub fn setKeepAlignerProperPairFlags(&mut self, value: bool) {
        self.keepAlignerProperPairFlags = value
    }
    pub fn setIncludeSecondaryAlignments(&mut self, value: bool) {
        self.includeSecondaryAlignments = value
    }
    pub fn addIfNotFiltered(
        &self,
        rec: SAMRecord,
        mut add: impl FnMut(SAMRecord) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.includeSecondaryAlignments || !rec.isSecondaryAlignment() {
            add(rec)?
        }
        Ok(())
    }
    pub fn isReservedTag(tag: &str) -> bool {
        // SAM tags are restricted to two ASCII characters.
        matches!(
            tag.as_bytes().first(),
            Some(b'a'..=b'z' | b'X' | b'Y' | b'Z')
        )
    }
    pub fn setValuesFromAlignment(
        &self,
        rec: &mut SAMRecord,
        alignment: &SAMRecord,
    ) -> HtsResult<()> {
        for attr in alignment
            .getAttributes()
            .map_err(|e| exception(e.className(), e))?
        {
            if (!Self::isReservedTag(&attr.tag) || self.attributesToRetain.contains(&attr.tag))
                && !self.attributesToRemove.contains(&attr.tag)
            {
                rec.setAttribute(attr.tag.as_str(), attr.value)
                    .map_err(|e| exception(e.className(), e))?;
            }
        }
        rec.setReadUnmappedFlag(alignment.getReadUnmappedFlag());
        // Sequence dictionaries on the two records need not have the same order.
        rec.setReferenceName(alignment.getReferenceName())
            .map_err(sam_error)?;
        rec.setAlignmentStart(alignment.getAlignmentStart());
        rec.setReadNegativeStrandFlag(alignment.getReadNegativeStrandFlag());
        rec.setSecondaryAlignment(alignment.isSecondaryAlignment());
        rec.setSupplementaryAlignmentFlag(alignment.getSupplementaryAlignmentFlag());
        if !alignment.getReadUnmappedFlag() {
            rec.setCigar(alignment.getCigar().map_err(sam_error)?.clone());
            rec.setMappingQuality(alignment.getMappingQuality());
        }
        if rec.getReadPairedFlag() {
            rec.setProperPairFlag(alignment.getProperPairFlag().map_err(sam_error)?)
        }
        if rec.getReadNegativeStrandFlag() {
            rec.reverseComplementInPlace(true).map_err(sam_error)?;
        }
        Ok(())
    }
    fn createNewCigarIfMapsOffEndOfReference(
        header: Option<&SAMFileHeader>,
        isUnmapped: bool,
        referenceIndex: i32,
        alignmentEnd: i32,
        readLength: i32,
        oldCigar: &Cigar,
    ) -> HtsResult<Option<Cigar>> {
        if isUnmapped {
            return Ok(None);
        }
        let seq=header.ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMFileHeader.getSequence(int)\" because \"header\" is null"))?
   .getSequenceByIndex(referenceIndex).ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because \"refseq\" is null"))?;
        let overhang = alignmentEnd.wrapping_sub(seq.getSequenceLength());
        if overhang <= 0 {
            return Ok(None);
        }
        let mut clipFrom = readLength.wrapping_sub(overhang).wrapping_add(1);
        let last = oldCigar
            .getCigarElement(oldCigar.numCigarElements() - 1)
            .map_err(cigar_error)?;
        if last.getOperator() == CigarOperator::S {
            clipFrom = clipFrom.wrapping_sub(last.getLength());
        }
        Ok(Some(Cigar::fromCigarElements(
            CigarUtil::softClipEndOfRead(clipFrom, oldCigar.getCigarElements())
                .map_err(cigar_error)?,
        )))
    }
    pub fn createNewCigarsIfMapsOffEndOfReference(rec: &mut SAMRecord) -> HtsResult<()> {
        if !rec.getReadUnmappedFlag() {
            if let Some(cigar) = Self::createNewCigarIfMapsOffEndOfReference(
                rec.getHeader(),
                false,
                rec.getReferenceIndex().map_err(sam_error)?,
                rec.getAlignmentEnd().map_err(sam_error)?,
                rec.getReadLength(),
                rec.getCigar().map_err(sam_error)?,
            )? {
                rec.setCigar(cigar);
            }
        }
        if SAMUtils::hasMateCigar(rec).map_err(|e| exception(e.className(), e))? {
            let mate = SAMUtils::getMateCigar(rec)
                .map_err(|e| exception(e.className(), e))?
                .ok_or_else(|| exception("java.lang.NullPointerException", "Mate CIGAR is null"))?;
            // Reuse the decoded mate CIGAR for the inclusive reference end.
            let index = rec.getMateReferenceIndex().map_err(sam_error)?;
            let end = rec
                .getMateAlignmentStart()
                .wrapping_add(mate.getReferenceLength())
                .wrapping_sub(1);
            if let Some(cigar) = Self::createNewCigarIfMapsOffEndOfReference(
                rec.getHeader(),
                rec.getMateUnmappedFlag().map_err(sam_error)?,
                index,
                end,
                mate.getReadLength(),
                &mate,
            )? {
                rec.setAttribute(SAMTag::MC, SAMTagValue::String(cigar.to_string()))
                    .map_err(|e| exception(e.className(), e))?;
            }
        }
        Ok(())
    }
    pub fn updateCigarForTrimmedOrClippedBases(
        &self,
        rec: &mut SAMRecord,
        alignment: &SAMRecord,
    ) -> HtsResult<()> {
        let trimmed = if !rec.getReadPairedFlag() || rec.getFirstOfPairFlag().map_err(sam_error)? {
            self.read1BasesTrimmed
        } else {
            self.read2BasesTrimmed
        }
        .unwrap_or(0);
        let notWritten = rec
            .getReadLength()
            .wrapping_sub(alignment.getReadLength().wrapping_add(trimmed));
        Self::createNewCigarsIfMapsOffEndOfReference(rec)?;
        let newCigar = CigarUtil::addSoftClippedBasesToEndsOfCigar(
            rec.getCigar().map_err(sam_error)?,
            rec.getReadNegativeStrandFlag(),
            notWritten,
            trimmed,
        )
        .map_err(cigar_error)?;
        rec.setCigar(newCigar);
        if self.clipAdapters {
            if let Some(clipFrom) = rec
                .getIntegerAttribute("XT")
                .map_err(|e| exception(e.className(), e))?
            {
                CigarUtil::softClip3PrimeEndOfRead(rec, clipFrom).map_err(cigar_error)?;
            }
        }
        Ok(())
    }
    pub fn clipForOverlappingReads(read1: &mut SAMRecord, read2: &mut SAMRecord) -> HtsResult<()> {
        if read1.getReadUnmappedFlag()
            || read2.getReadUnmappedFlag()
            || read1.getReadNegativeStrandFlag() == read2.getReadNegativeStrandFlag()
        {
            return Ok(());
        }
        let (pos, neg) = if read1.getReadNegativeStrandFlag() {
            (read2, read1)
        } else {
            (read1, read2)
        };
        let negEnd = neg.getAlignmentEnd().map_err(sam_error)?;
        if pos.getAlignmentStart() < negEnd {
            let posDiff = pos
                .getAlignmentEnd()
                .map_err(sam_error)?
                .wrapping_sub(negEnd);
            let negDiff = pos
                .getAlignmentStart()
                .wrapping_sub(neg.getAlignmentStart());
            for (r, diff) in [(pos, posDiff), (neg, negDiff)] {
                if diff > 0 {
                    let len = r.getReadLength();
                    CigarUtil::softClip3PrimeEndOfRead(
                        r,
                        len.min(len.wrapping_sub(diff).wrapping_add(1)),
                    )
                    .map_err(cigar_error)?;
                }
            }
        }
        Ok(())
    }
    pub fn transferAlignmentInfoToFragment(
        &self,
        unaligned: &mut SAMRecord,
        aligned: &SAMRecord,
    ) -> HtsResult<()> {
        self.setValuesFromAlignment(unaligned, aligned)?;
        self.updateCigarForTrimmedOrClippedBases(unaligned, aligned)?;
        if SAMUtils::cigarMapsNoBasesToRef(unaligned.getCigar().map_err(sam_error)?)
            || SAMUtils::recordMapsEntirelyBeyondEndOfReference(aligned)
                .map_err(|e| exception(e.className(), e))?
        {
            SAMUtils::makeReadUnmapped(unaligned).map_err(|e| exception(e.className(), e))?
        }
        Ok(())
    }
    pub fn transferAlignmentInfoToPairedRead(
        &self,
        first: &mut SAMRecord,
        second: &mut SAMRecord,
        a: Option<&SAMRecord>,
        b: Option<&SAMRecord>,
    ) -> HtsResult<()> {
        if let Some(a) = a {
            self.transferAlignmentInfoToFragment(first, a)?
        }
        if let Some(b) = b {
            self.transferAlignmentInfoToFragment(second, b)?
        }
        if self.isClipOverlappingReads() {
            Self::clipForOverlappingReads(first, second)?;
        }
        SamPairUtil::setMateInfoWithCigar(second, first, self.addMateCigar)
            .map_err(|e| exception(e.className(), e))?;
        if !self.keepAlignerProperPairFlags {
            SamPairUtil::setProperPairFlags(second, first, &self.expectedOrientations)
                .map_err(|e| exception(e.className(), e))?;
        }
        Ok(())
    }
}

use crate::{
    hits_for_insert::HitsForInsert, multi_hit_aligned_read_iterator::MultiHitAlignedReadIterator,
    primary_alignment_selection_strategy::PrimaryAlignmentSelectionStrategy,
    queryname_sam::writer_error,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileWalker,
    util::{SequenceUtil, SortingCollection, SortingError},
    BAMRecordCodec, SAMFileWriterFactory, SAMProgramRecord, SAMRecordComparator,
    SAMRecordCoordinateComparator, SAMRecordQueryNameComparator, SortOrder,
};
use std::{cell::RefCell, path::Path, sync::Arc};

fn gatkError(msg: impl std::fmt::Display) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        msg,
    )
}
fn illegalState(msg: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalStateException", msg)
}
pub(crate) fn sortError(e: SortingError) -> Failure {
    exception(e.className(), e)
}
pub(crate) fn compare<C: SAMRecordComparator>(
    order: &C,
    a: &SAMRecord,
    b: &SAMRecord,
    failed: &RefCell<Option<Failure>>,
) -> i32 {
    order.compare(a, b).unwrap_or_else(|e| {
        failed.borrow_mut().get_or_insert_with(|| sam_error(e));
        0
    })
}
pub(crate) struct AlignmentOutput<'a> {
    pub header: SAMFileHeader,
    pub programRecord: Option<&'a SAMProgramRecord>,
    pub alignedReadsOnly: bool,
    pub bisulfiteSequence: bool,
    pub sortOrder: SortOrder,
    pub targetBamFile: &'a Path,
    pub referenceFasta: &'a Path,
    pub refSeq: &'a mut ReferenceSequenceFileWalker<'static>,
}
fn nextAligned<I, S>(it: &mut MultiHitAlignedReadIterator<I, S>) -> HtsResult<Option<HitsForInsert>>
where
    I: Iterator<Item = HtsResult<SAMRecord>>,
    S: std::ops::DerefMut,
    S::Target: PrimaryAlignmentSelectionStrategy,
{
    it.hasNext().then(|| it.next()).transpose()
}
fn maybeSetPgTag(
    rec: &mut SAMRecord,
    header: &Arc<SAMFileHeader>,
    pg: Option<&SAMProgramRecord>,
) -> HtsResult<()> {
    rec.setHeaderStrict(Arc::clone(header)).map_err(sam_error)?;
    if let Some(p) = pg {
        rec.setAttribute(
            SAMTag::PG,
            p.getProgramGroupId()
                .map(|s| SAMTagValue::String(s.to_owned())),
        )
        .map_err(|e| exception(e.className(), e))?;
    }
    Ok(())
}

impl AbstractAlignmentMerger {
    fn transferHits<F: FnMut(SAMRecord) -> HtsResult<()>>(
        &self,
        rec: SAMRecord,
        secondOfPair: Option<SAMRecord>,
        hits: &HitsForInsert,
        add: &mut F,
    ) -> HtsResult<()> {
        let clone = hits.numHits() > 1 || hits.hasSupplementalHits();
        if let Some(second) = secondOfPair {
            let mut source = Some((rec, second));
            let mut primaries = [None, None];
            let supp = [
                hits.getSupplementalFirstOfPairOrFragment(),
                hits.getSupplementalSecondOfPair(),
            ];
            for i in 0..hits.numHits() {
                let a = hits.getFirstOfPair(i);
                let b = hits.getSecondOfPair(i);
                let primary = a.is_some_and(|r| !r.isSecondaryOrSupplementary())
                    || b.is_some_and(|r| !r.isSecondaryOrSupplementary());
                let (mut one, mut two) = if clone {
                    source.as_ref().unwrap().clone()
                } else {
                    source.take().unwrap()
                };
                self.transferAlignmentInfoToPairedRead(&mut one, &mut two, a, b)?;
                // A mate is needed after the primary is moved into the sorter only
                // when the opposite end has supplementary alignments.
                if primary {
                    if !supp[0].is_empty() {
                        primaries[1] = Some(two.clone())
                    }
                    if !supp[1].is_empty() {
                        primaries[0] = Some(one.clone())
                    }
                }
                if !one.getReadUnmappedFlag() || primary {
                    self.addIfNotFiltered(one, &mut *add)?
                }
                if !two.getReadUnmappedFlag() || primary {
                    self.addIfNotFiltered(two, &mut *add)?
                }
            }
            if let Some((r1, r2)) = source {
                for (src, group, mate) in
                    [(&r1, supp[0], &primaries[1]), (&r2, supp[1], &primaries[0])]
                {
                    for hit in group {
                        let mut out = src.clone();
                        self.transferAlignmentInfoToFragment(&mut out, hit)?;
                        if let Some(mate) = mate {
                            SamPairUtil::setMateInformationOnSupplementalAlignmentWithCigar(
                                &mut out,
                                mate,
                                self.addMateCigar,
                            )
                            .map_err(|e| exception(e.className(), e))?;
                        }
                        self.addIfNotFiltered(out, &mut *add)?;
                    }
                }
            }
        } else {
            if !clone {
                let mut out = rec;
                self.transferAlignmentInfoToFragment(&mut out, hits.getFragment(0)?)?;
                return self.addIfNotFiltered(out, add);
            }
            for i in 0..hits.numHits() {
                let mut out = rec.clone();
                self.transferAlignmentInfoToFragment(&mut out, hits.getFragment(i)?)?;
                self.addIfNotFiltered(out, &mut *add)?;
            }
            for hit in hits.getSupplementalFirstOfPairOrFragment() {
                let mut out = rec.clone();
                self.transferAlignmentInfoToFragment(&mut out, hit)?;
                self.addIfNotFiltered(out, &mut *add)?;
            }
        }
        Ok(())
    }

    pub(crate) fn mergeAlignment<I, J>(
        &self,
        mut unmapped: I,
        aligned: J,
        selection: &mut dyn PrimaryAlignmentSelectionStrategy,
        output: AlignmentOutput<'_>,
        original: &SAMFileHeader,
    ) -> HtsResult<()>
    where
        I: Iterator<Item = HtsResult<SAMRecord>>,
        J: Iterator<Item = HtsResult<SAMRecord>>,
    {
        let mut alignedIterator = MultiHitAlignedReadIterator::new(aligned, selection)?;
        let mut next = nextAligned(&mut alignedIterator)?;
        if let Some(pg) = output.programRecord {
            if original
                .getProgramRecords()
                .iter()
                .any(|p| p.getId() == pg.getId())
            {
                return Err(gatkError(
                    "Program Record ID already in use in unmapped BAM file.",
                ));
            }
        }
        let header = Arc::new(output.header);
        let issue = RefCell::new(None);
        let mut sorted = SortingCollection::newInstance(
            BAMRecordCodec::new(header.clone()),
            |a: &SAMRecord, b: &SAMRecord| {
                compare(&SAMRecordCoordinateComparator::new(), a, b, &issue)
            },
            MAX_RECORDS_IN_RAM as i32,
        )
        .map_err(sortError)?
        .withJava17RunSort();
        while let Some(rec) = unmapped.next() {
            let mut rec = rec?;
            maybeSetPgTag(&mut rec, &header, output.programRecord)?;
            let name = rec.getReadName().unwrap_or("null");
            let second = if rec.getReadPairedFlag() {
                let mut mate = unmapped
                    .next()
                    .ok_or_else(|| exception("java.util.NoSuchElementException", "null"))??;
                maybeSetPgTag(&mut mate, &header, output.programRecord)?;
                let mateName = mate.getReadName().unwrap_or("null");
                if name != mateName {
                    return Err(gatkError(format!(
                        "Second read from pair not found in unmapped bam: {name}, {mateName}"
                    )));
                }
                if !rec.getFirstOfPairFlag().map_err(sam_error)? {
                    return Err(gatkError(format!(
                        "First record in unmapped bam is not first of pair: {name}"
                    )));
                }
                if !mate.getReadPairedFlag() {
                    return Err(gatkError(format!(
                        "Second record in unmapped bam is not marked as paired: {mateName}"
                    )));
                }
                if !mate.getSecondOfPairFlag().map_err(sam_error)? {
                    return Err(gatkError(format!(
                        "Second record in unmapped bam is not second of pair: {mateName}"
                    )));
                }
                Some(mate)
            } else {
                None
            };
            if let Some(hits) = next.as_ref() {
                let alignedName = hits.getReadName()?.unwrap_or("null");
                if name == alignedName {
                    self.transferHits(rec, second, hits, &mut |r| {
                        sorted.add(r).map_err(sortError)
                    })?;
                    next = nextAligned(&mut alignedIterator)?;
                    continue;
                }
                if SAMRecordQueryNameComparator::compareReadNames(name, alignedName) > 0 {
                    return Err(illegalState(format!("Aligned record iterator ({alignedName}) is behind the unmapped reads ({name})")));
                }
            }
            if !output.alignedReadsOnly {
                sorted.add(rec).map_err(sortError)?;
                if let Some(mate) = second {
                    sorted.add(mate).map_err(sortError)?
                }
            }
        }
        drop(unmapped);
        // GATK checks the iterator *after* its prefetched group. Preserve the
        // exact failure position, including the single trailing group case.
        if alignedIterator.hasNext() {
            let remain = alignedIterator.next()?;
            return Err(illegalState(format!(
                "Reads remaining on alignment iterator: {}!",
                remain.getReadName()?.unwrap_or("null")
            )));
        }
        alignedIterator.close();
        let writerHeader = if output.sortOrder == SortOrder::coordinate {
            header.clone()
        } else {
            let mut copy = header
                .tryClone()
                .map_err(|e| exception("htsjdk.samtools.SAMException", e))?;
            copy.setSortOrder(output.sortOrder);
            Arc::new(copy)
        };
        let mut writer = SAMFileWriterFactory::new()
            .makeWriter(
                writerHeader,
                output.sortOrder == SortOrder::coordinate,
                output.targetBamFile,
                Some(output.referenceFasta),
            )
            .map_err(writer_error)?;
        let mut records = sorted.iterator().map_err(sortError)?;
        if let Some(err) = issue.take() {
            return Err(err);
        }
        for item in &mut records {
            let mut r = item.map_err(sortError)?;
            if let Some(err) = issue.take() {
                return Err(err);
            }
            if !r.getReadUnmappedFlag() {
                let index = header.getSequenceIndex(r.getReferenceName());
                let bases = output
                    .refSeq
                    .get(index)
                    .map_err(|e| exception(e.getClassName(), e))?
                    .getBases();
                let nm = SequenceUtil::calculateSamNmTagWithOptions(
                    &r,
                    bases,
                    0,
                    output.bisulfiteSequence,
                )
                .map_err(|e| exception(e.className(), e))?;
                r.setAttribute(SAMTag::NM, SAMTagValue::Integer(nm))
                    .map_err(|e| exception(e.className(), e))?;
                if r.getBaseQualities().is_some_and(|q| !q.is_empty()) {
                    let uq = SequenceUtil::sumQualitiesOfMismatchesWithOptions(
                        &r,
                        bases,
                        0,
                        output.bisulfiteSequence,
                    )
                    .map_err(|e| exception(e.className(), e))?;
                    r.setAttribute(SAMTag::UQ, SAMTagValue::Integer(uq))
                        .map_err(|e| exception(e.className(), e))?;
                }
            }
            writer.addAlignment(r).map_err(writer_error)?;
        }
        writer.close().map_err(writer_error)?;
        drop(records);
        sorted.cleanup();
        Ok(())
    }
}
