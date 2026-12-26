//! Classify each retained read, followed by one end-of-partition sentinel.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    ks_window_finder::KSWindowFinder,
    sv_breakpoint_evidence::{BreakpointEvidence, ReadKind},
    sv_interval::SVInterval,
    sv_interval_tree::SVIntervalTree,
    sv_read_filter::SVReadFilter,
    sv_read_metadata::ReadMetadata,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};
const MIN_SOFT_CLIP_LEN: i32 = 30;
const MIN_INDEL_LEN: i32 = 40;
const MIN_QUALITY: i8 = 15;
const MAX_LOW_QUALITY_SCORES: usize = 3;
const MAX_NON_OUTLIER_ZISH_SCORE: f32 = 6.0;
pub(crate) struct ReadClassifier<'a> {
    metadata: &'a ReadMetadata,
    filter: &'a SVReadFilter,
    regionsToIgnore: &'a SVIntervalTree,
    smallIndelFinder: KSWindowFinder<'a>,
}

fn isHighQualityRegion(read: &SAMRecord, idx: i32) -> HtsResult<bool> {
    let quals = read.getBaseQualities().unwrap_or_default();
    let mut low = 0;
    for pos in idx..idx + MIN_SOFT_CLIP_LEN {
        let q=quals.get(pos as usize).ok_or_else(||Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {pos} out of bounds for length {}",quals.len())))?;
        if (*q as i8) < MIN_QUALITY {
            low += 1;
            if low > MAX_LOW_QUALITY_SCORES {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

impl<'a> ReadClassifier<'a> {
    pub(crate) fn new(
        metadata: &'a ReadMetadata,
        filter: &'a SVReadFilter,
        regionsToIgnore: &'a SVIntervalTree,
    ) -> Self {
        Self {
            metadata,
            filter,
            regionsToIgnore,
            smallIndelFinder: KSWindowFinder::new(metadata),
        }
    }
    pub(crate) fn apply<'r>(
        &mut self,
        input: Option<&'r (SAMRecord, i32, i32)>,
    ) -> HtsResult<Vec<BreakpointEvidence<'r>>> {
        let mut evidence = Vec::new();
        let Some((read, contig, aligned)) = input else {
            self.smallIndelFinder.checkHistograms(&mut evidence)?;
            return Ok(evidence);
        };
        // isMappedToPrimaryContig and isEvidence were applied while
        // loading. Here the upstream interval excludes getEnd() itself.
        let interval = SVInterval::new(
            *contig,
            read.getAlignmentStart(),
            read.getAlignmentEnd().map_err(user)?,
        )?;
        if SVReadFilter::containedInRegionToIgnore(interval, self.regionsToIgnore) {
            return Ok(evidence);
        }
        self.checkForSplitRead(read, *contig, &mut evidence)?;
        if SVReadFilter::isPrimaryLine(read) {
            let library = self.metadata.getLibraryIndex(read)?;
            self.checkDiscordantPair(read, *contig, library, &mut evidence)?;
            if self.filter.isTemplateLenTestable(read, *aligned)? {
                self.smallIndelFinder.testReadAndGatherEvidence(
                    read,
                    *contig,
                    library,
                    &mut evidence,
                )?;
            }
        }
        Ok(evidence)
    }
    fn checkForSplitRead<'r>(
        &self,
        read: &'r SAMRecord,
        contig: i32,
        evidence: &mut Vec<BreakpointEvidence<'r>>,
    ) -> HtsResult<()> {
        let elements = read.getCigar().map_err(user)?.getCigarElements();
        if elements.is_empty() {
            return Ok(());
        }
        for left in [true, false] {
            let mut idx = if left { 0 } else { elements.len() - 1 };
            if elements[idx].getOperator() == CigarOperator::H && elements.len() > 1 {
                idx = if left { 1 } else { elements.len() - 2 }
            }
            let element = elements[idx];
            if element.getOperator() != CigarOperator::S || element.getLength() < MIN_SOFT_CLIP_LEN
            {
                continue;
            }
            let start = if left {
                element.getLength() - MIN_SOFT_CLIP_LEN
            } else {
                read.getReadLength() - element.getLength()
            };
            if isHighQualityRegion(read, start)? {
                evidence.push(BreakpointEvidence::splitRead(
                    read,
                    self.metadata,
                    contig,
                    left,
                    self.filter.0.minEvidenceMapQ,
                )?)
            }
        }
        let mut locus = read.getAlignmentStart();
        for e in elements {
            let op = e.getOperator();
            if e.getLength() >= MIN_INDEL_LEN {
                match op {
                    CigarOperator::I => {
                        evidence.push(BreakpointEvidence::largeIndel(read, contig, locus)?)
                    }
                    CigarOperator::D => evidence.push(BreakpointEvidence::largeIndel(
                        read,
                        contig,
                        locus.wrapping_add(e.getLength() / 2),
                    )?),
                    _ => (),
                }
            }
            if op.consumesReferenceBases() {
                locus = locus.wrapping_add(e.getLength());
            }
        }
        Ok(())
    }
    fn checkDiscordantPair<'r>(
        &self,
        read: &'r SAMRecord,
        contig: i32,
        library: usize,
        evidence: &mut Vec<BreakpointEvidence<'r>>,
    ) -> HtsResult<()> {
        if !read.getReadPairedFlag() {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: Cannot get mate information for an unpaired read".into()));
        }
        let stats = &self.metadata.libraries[library].1;
        let overhang = self.filter.0.allowedShortFragmentOverhang;
        let reverse = read.getReadNegativeStrandFlag();
        let start = read.getAlignmentStart();
        let mateStart = read.getMateAlignmentStart();
        let kind =
            if read.getFlags() & 8 != 0 || read.getMateReferenceName() == "*" || mateStart == 0 {
                ReadKind::MateUnmapped
            } else {
                let mateContig = self.metadata.getContigID(read.getMateReferenceName())?;
                if contig != mateContig {
                    if self.metadata.crossContigsToIgnore.contains(&mateContig) {
                        return Ok(());
                    }
                    ReadKind::InterContigPair
                } else if reverse == (read.getFlags() & 32 != 0) {
                    ReadKind::SameStrandPair
                } else if (reverse && start.wrapping_add(overhang) < mateStart)
                    || (!reverse && start.wrapping_sub(overhang) > mateStart)
                {
                    ReadKind::OutiesPair
                } else if stats.getZishScore(read.getInferredInsertSize().wrapping_abs())?
                    > MAX_NON_OUTLIER_ZISH_SCORE
                {
                    ReadKind::WeirdTemplateSize
                } else {
                    return Ok(());
                }
            };
        evidence.push(BreakpointEvidence::discordantPair(
            read,
            self.metadata,
            contig,
            kind,
            stats.getMaxNonOutlierFragmentSize(),
            self.filter.0.minEvidenceMapQ,
        )?);
        Ok(())
    }
}
