//! Realignment of human variant-supporting reads and joint placement of
//! their local consensus sequences. The pinned BWA library performs mapping.
#![allow(non_snake_case)]

use crate::{
    bwa_mem_aligner::{Alignment, BwaMemAligner},
    bwa_mem_alignment::BwaMemAlignment,
    bwa_mem_index::BwaMemIndex,
    failure::{Failure, HtsResult},
    queryname_sam::sam_error,
    read_utils_native::{getReadIndexForReferenceCoordinate, getSoftStart},
    realignment_argument_collection::RealignmentArgumentCollection,
    simple_interval::SimpleInterval,
    sv_strand::Strand,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        util::{Locatable, OverlapDetector},
        CigarElement, CigarOperator, SAMFlag, SAMRecord,
    },
    variant::variantcontext::VariantContext,
};
use std::collections::{hash_map::Entry, HashMap};

pub struct RealignmentEngine {
    aligner: BwaMemAligner<'static>,
    numberOfRegularContigs: i32,
}

impl RealignmentEngine {
    /// The index is verified and sealed before the native library maps it.
    pub fn new(rfac: &RealignmentArgumentCollection) -> HtsResult<Self> {
        let image = rfac.bwaMemIndexImage.as_deref()
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        let index = BwaMemIndex::openPinnedImage(image)?;
        // Only pass usable numerical options to the pinned native code.
        if rfac.minSeedLength <= 0 || !rfac.splitFactor.is_finite()
            || !rfac.dropRatio.is_finite() || rfac.splitFactor <= 0.0
            || !(0.0..=1.0).contains(&rfac.dropRatio)
            || rfac.minSeedLength as f64 * rfac.splitFactor >= i32::MAX as f64
        {
            return Err(Failure(69, "Unsupported BWA realignment options".into()));
        }
        let mut aligner = BwaMemAligner::withOwnedIndex(index)?;
        aligner.setMinSeedLengthOption(rfac.minSeedLength)?;
        aligner.setDropRatioOption(rfac.dropRatio as f32)?;
        aligner.setSplitFactorOption(rfac.splitFactor as f32)?;
        aligner.setFlagOption(BwaMemAligner::MEM_F_ALL)?;
        Ok(Self { aligner, numberOfRegularContigs: rfac.numRegularContigs })
    }

    pub fn supportsVariant(
        read: &SAMRecord,
        vc: &VariantContext,
        indelStartTolerance: i32,
    ) -> HtsResult<bool> {
        let readBases = read.tryGetReadBases().map_err(sam_error)?.unwrap_or_default();
        let softStart = getSoftStart(read)?;
        let cigar = read.getCigar().map_err(sam_error)?;
        let Some((position, op)) = getReadIndexForReferenceCoordinate(
            softStart, cigar, vc.getStart(),
        ) else {
            return Ok(false);
        };
        if position == -1 || (vc.isSNP() && op == CigarOperator::D) {
            return Ok(false);
        }

        let referenceLength = vc.getReference().length();
        // Keep ALT order. The indel branch observes only direction, not
        // length, so a second indel of the same direction cannot change a
        // completed negative scan of this CIGAR.
        let mut checked = [false; 2];
        for allele in vc.getAlternateAlleles() {
            if allele.length() == referenceLength {
                // ArrayUtils.subarray clips both bounds and returns the empty
                // array for a reversed range or a start beyond the end.
                let start = position.max(0) as usize;
                let end = (position.wrapping_add(allele.length()).max(0) as usize)
                    .min(readBases.len());
                if allele.basesMatch(readBases.get(start..end).unwrap_or_default()) {
                    return Ok(true);
                }
            } else {
                let isDeletion = allele.length() < referenceLength;
                if std::mem::replace(&mut checked[isDeletion as usize], true) {
                    continue;
                }
                let mut readPosition = 0i32;
                for element in cigar.getCigarElements() {
                    // The original advances only outside the tolerance window,
                    // by the full element length regardless of operator.
                    if readPosition.wrapping_sub(position).wrapping_abs() <= indelStartTolerance {
                        if (isDeletion && Self::mightSupportDeletion(element)) ||
                            (!isDeletion && Self::mightSupportInsertion(element)) {
                            return Ok(true);
                        }
                    } else {
                        readPosition = readPosition.wrapping_add(element.getLength());
                    }
                }
            }
        }
        Ok(false)
    }

    fn mightSupportDeletion(element: &CigarElement) -> bool {
        matches!(element.getOperator(), CigarOperator::D | CigarOperator::S)
    }

    fn mightSupportInsertion(element: &CigarElement) -> bool {
        matches!(element.getOperator(), CigarOperator::I | CigarOperator::S)
    }

    pub fn realign(&self, sequence: &[u8]) -> HtsResult<Vec<Alignment>> {
        let mut alignments = self.aligner.alignSeqs(&[sequence])?.into_iter().next()
            .ok_or_else(|| Failure(3, "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into()))?;
        alignments.retain(|a| a.asAlignment().refId >= 0);
        if alignments.len() != 1 {
            alignments.retain(|a| a.asAlignment().refId < self.numberOfRegularContigs);
        }
        Ok(alignments)
    }

    /// As in the Java HashSet, the order of the groups is unspecified.
    /// The consumer orders them by joint score. Preserve the input order
    /// within each group after the stable sort by number of alignments.
    pub fn findJointAlignments<'a>(
        allUnitigAlignments: &mut [Vec<BwaMemAlignment<'a>>],
        maxReasonableFragmentLength: i32,
    ) -> HtsResult<Vec<Vec<BwaMemAlignment<'a>>>> {
        if allUnitigAlignments.is_empty() {
            return Ok(Vec::new());
        }
        if allUnitigAlignments.len() == 1 {
            return Ok(allUnitigAlignments[0].iter().map(|&a| vec![a]).collect());
        }

        allUnitigAlignments.sort_by_key(Vec::len);
        let padding = maxReasonableFragmentLength.wrapping_neg() / 2;
        let mut detectors = Vec::with_capacity(allUnitigAlignments.len());
        let mut intervals = Vec::with_capacity(allUnitigAlignments[0].len());
        for (i, alignments) in allUnitigAlignments.iter().enumerate() {
            let mut detector = OverlapDetector::new(padding, padding);
            for (id, alignment) in alignments.iter().enumerate() {
                let interval = Self::convertToInterval(alignment)?;
                detector.addLhs(id, &interval).map_err(|e| Failure(3, e))?;
                if i == 0 {
                    intervals.push(interval);
                }
            }
            detectors.push(detector);
        }

        // BwaMemAlignment uses object identity. Each independently emitted
        // alignment gets its own id within the corresponding BWA result list.
        let mut seen = HashMap::new();
        let mut commonAlignments = Vec::new();
        'anchor: for (alignment, interval) in allUnitigAlignments[0].iter().zip(&intervals) {
            let strand = Self::getStrand(alignment);
            let mut ids = Vec::with_capacity(detectors.len());
            let mut ambiguous = false;
            for (detector, candidates) in detectors.iter().zip(allUnitigAlignments.iter()) {
                let mut best: Option<usize> = None;
                let mut tie = false;
                for id in detector.getOverlaps(interval) {
                    let a = &candidates[id];
                    if Self::getStrand(a) != strand {
                        continue;
                    }
                    if let Some(previous) = best {
                        let score = candidates[previous].alignerScore;
                        if a.alignerScore <= score {
                            tie |= a.alignerScore == score;
                            continue;
                        }
                    }
                    best = Some(id);
                    tie = false;
                }
                let Some(id) = best else {
                    continue 'anchor;
                };
                ids.push(id);
                ambiguous |= tie;
            }
            if ambiguous {
                // OverlapDetector uses HashSet encounter order to break ties.
                // A Rust hash or index order could change the reported locus.
                return Err(Failure(69, "Joint alignment requires a Java identity-hash tie break".into()));
            }
            if let Entry::Vacant(entry) = seen.entry(ids) {
                commonAlignments.push(allUnitigAlignments.iter().zip(entry.key())
                    .map(|(candidates, &id)| candidates[id]).collect());
                entry.insert(());
            }
        }
        Ok(commonAlignments)
    }

    fn convertToInterval(alignment: &BwaMemAlignment<'_>) -> HtsResult<ReferenceInterval> {
        let name = alignment.refId.to_string();
        SimpleInterval::new(Some(&name), alignment.refStart.wrapping_add(1), alignment.refEnd)
            .map(ReferenceInterval)
            .map_err(|e| Failure(3, e.to_string()))
    }

    fn getStrand(alignment: &BwaMemAlignment<'_>) -> Strand {
        if SAMFlag::READ_REVERSE_STRAND.isSet(alignment.samFlag) {
            Strand::NEGATIVE
        } else {
            Strand::POSITIVE
        }
    }
}

// Avoid allocating a second copy of the validated interval for HTSJDK.
struct ReferenceInterval(SimpleInterval);

impl Locatable for ReferenceInterval {
    fn getContig(&self) -> Option<&str> { Some(self.0.getContig()) }
    fn getStart(&self) -> i32 { self.0.getStart() }
    fn getEnd(&self) -> i32 { self.0.getEnd() }
}
