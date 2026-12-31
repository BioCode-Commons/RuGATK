//! HaplotypeCaller reference confidence before and after realignment.
#![allow(non_snake_case)]

#[path = "ReferenceConfidenceModel/native.rs"]
pub mod native;

use crate::alignment_utils::GAP_CHARACTER;
use crate::nucleotide::Nucleotide;

/// Array exceptions raised by the corresponding Java methods.
#[derive(Debug, PartialEq, Eq)]
pub enum ArrayError {
    NegativeArraySize(i32),
    ArrayIndexOutOfBounds { index: i32, length: usize },
}

#[inline]
fn element<T: Copy>(array: &[T], index: i32) -> Result<T, ArrayError> {
    array
        .get(index as usize)
        .copied()
        .ok_or(ArrayError::ArrayIndexOutOfBounds {
            index,
            length: array.len(),
        })
}

#[inline]
pub fn isMismatchAndNotAnAlignmentGap(readBase: u8, refBase: u8) -> bool {
    !Nucleotide::intersectBytes(readBase, refBase) && readBase != GAP_CHARACTER
}

pub fn calculateBaselineMMQualities(
    readBases: &[u8],
    readQuals: &[u8],
    readStart: i32,
    refBases: &[u8],
    refStart: i32,
) -> Result<Vec<i32>, ArrayError> {
    let n = (readBases.len() as i32)
        .wrapping_sub(readStart)
        .min((refBases.len() as i32).wrapping_sub(refStart));
    let mut results = vec![0; usize::try_from(n).map_err(|_| ArrayError::NegativeArraySize(n))?];
    let mut sum = 0i32;
    for i in (0..n).rev() {
        let readIndex = readStart.wrapping_add(i);
        let readBase = element(readBases, readIndex)?;
        let refBase = element(refBases, refStart.wrapping_add(i))?;
        if isMismatchAndNotAnAlignmentGap(readBase, refBase) {
            sum = sum.wrapping_add(i32::from(element(readQuals, readIndex)? as i8));
        }
        results[i as usize] = sum;
    }
    Ok(results)
}

/// The callback sets a bit in the caller's mask. Insertions and deletions add
/// marks to the same mask before the calling method flips the informative range.
#[allow(clippy::too_many_arguments)]
pub fn traverseEndOfReadForIndelMismatches(
    mut setInformativeBase: impl FnMut(usize),
    readStart: i32,
    readBases: &[u8],
    readQuals: &[u8],
    lastReadBaseToMarkAsIndelRelevant: i32,
    secondaryReadBreakPosition: i32,
    refStart: i32,
    refBases: &[u8],
    baselineMMSums: &[i32],
    indelSize: i32,
    insertion: bool,
) -> Result<(), ArrayError> {
    let globalMismatchCostForReadAlignedToReference = element(baselineMMSums, 0)?;
    let mut baseQualitySum = 0i32;
    let (insertionLength, deletionLength) = if insertion {
        (indelSize, 0)
    } else {
        (0, indelSize)
    };
    let numberOfBasesToDirectlyCompare = (readBases.len() as i32)
        .wrapping_sub(readStart)
        .wrapping_sub(insertionLength)
        .min(
            (refBases.len() as i32)
                .wrapping_sub(refStart)
                .wrapping_sub(deletionLength),
        );
    let mut readOffset = numberOfBasesToDirectlyCompare
        .wrapping_add(insertionLength)
        .wrapping_sub(1);
    let mut refOffset = numberOfBasesToDirectlyCompare
        .wrapping_add(deletionLength)
        .wrapping_sub(1);
    while readOffset >= 0 && refOffset >= 0 {
        let readIndex = readStart.wrapping_add(readOffset);
        let readBase = element(readBases, readIndex)?;
        let refBase = element(refBases, refStart.wrapping_add(refOffset))?;
        if isMismatchAndNotAnAlignmentGap(readBase, refBase) {
            baseQualitySum =
                baseQualitySum.wrapping_add(i32::from(element(readQuals, readIndex)? as i8));
            if baseQualitySum > globalMismatchCostForReadAlignedToReference {
                break;
            }
        }
        let siteOfRealComparisonPoint = readOffset.min(refOffset);
        let site = readStart.wrapping_add(siteOfRealComparisonPoint);
        if element(readBases, site)? != GAP_CHARACTER
            && site < lastReadBaseToMarkAsIndelRelevant
            && site <= secondaryReadBreakPosition
            && element(baselineMMSums, siteOfRealComparisonPoint)? >= baseQualitySum
        {
            setInformativeBase(site as usize);
        }
        readOffset -= 1;
        refOffset -= 1;
    }
    Ok(())
}

pub const INDEL_INFORMATIVE_BASES_CACHE_ATTRIBUTE_NAME: &str = "IDL";

/// Words are in the same order as java.util.BitSet.toLongArray().
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IndelInformativeBases {
    words: Vec<u64>,
}

impl IndelInformativeBases {
    pub fn from_words(words: Vec<u64>) -> Self {
        Self { words }
    }

    pub fn words(&self) -> &[u64] {
        &self.words
    }

    /// Query an existing IDL cache without loading the read or its reference window.
    pub fn get(&self, bit: i32) -> Result<bool, IndelEvidenceError> {
        let index = usize::try_from(bit).map_err(|_| IndelEvidenceError::NegativeBitIndex(bit))?;
        Ok(self
            .words
            .get(index / 64)
            .is_some_and(|word| word & (1 << (index % 64)) != 0))
    }

    fn set(&mut self, index: usize) {
        let word = index / 64;
        if word >= self.words.len() {
            self.words.resize(word + 1, 0);
        }
        self.words[word] |= 1 << (index % 64);
    }

    fn flip_prefix(&mut self, end: i32) -> Result<(), IndelEvidenceError> {
        let end = usize::try_from(end).map_err(|_| IndelEvidenceError::NegativeFlipEnd(end))?;
        let words = end.div_ceil(64);
        if self.words.len() < words {
            self.words.resize(words, 0);
        }
        for word in &mut self.words[..end / 64] {
            *word = !*word;
        }
        if end % 64 != 0 {
            self.words[end / 64] ^= (1u64 << (end % 64)) - 1;
        }
        Ok(())
    }
}

#[derive(Debug, PartialEq, Eq)]
pub enum IndelEvidenceError {
    Array(ArrayError),
    InvalidStart(&'static str),
    NegativeBitIndex(i32),
    NegativeFlipEnd(i32),
    /// An error from the caller's aligned-read accessor.
    ReadAccess,
}

impl From<ArrayError> for IndelEvidenceError {
    fn from(error: ArrayError) -> Self {
        Self::Array(error)
    }
}

/// The caller retains the IDL transient attribute with the read. Obtain aligned bases
/// lazily because the cache and the end-of-read checks precede alignment in GATK.
#[allow(clippy::too_many_arguments)]
pub fn readHasNoPlausibleIdealsOfSize<B: AsRef<[u8]>, Q: AsRef<[u8]>>(
    cachedResult: &mut Option<IndelInformativeBases>,
    readLength: i32,
    readStart: i32,
    refBases: &[u8],
    refStart: i32,
    maxIndelSize: i32,
    useCachedResults: bool,
    alignedRead: impl FnOnce() -> Result<(B, Q), IndelEvidenceError>,
) -> Result<bool, IndelEvidenceError> {
    readHasNoPlausibleIdealsOfSizeWithLength(
        cachedResult,
        || Ok(readLength),
        readStart,
        refBases,
        refStart,
        maxIndelSize,
        useCachedResults,
        alignedRead,
    )
}

#[allow(clippy::too_many_arguments)]
fn readHasNoPlausibleIdealsOfSizeWithLength<B: AsRef<[u8]>, Q: AsRef<[u8]>>(
    cachedResult: &mut Option<IndelInformativeBases>,
    read_length: impl FnOnce() -> Result<i32, IndelEvidenceError>,
    readStart: i32,
    refBases: &[u8],
    refStart: i32,
    maxIndelSize: i32,
    useCachedResults: bool,
    alignedRead: impl FnOnce() -> Result<(B, Q), IndelEvidenceError>,
) -> Result<bool, IndelEvidenceError> {
    if useCachedResults {
        if let Some(result) = cachedResult {
            return result.get(readStart);
        }
    }
    if readStart < 0 {
        return Err(IndelEvidenceError::InvalidStart("readStart must >= 0"));
    }
    if refStart < 0 {
        return Err(IndelEvidenceError::InvalidStart("refStart must >= 0"));
    }
    let readLength = read_length()?;
    let length =
        usize::try_from(readLength).map_err(|_| ArrayError::NegativeArraySize(readLength))?;
    let mut informativeBases = IndelInformativeBases {
        words: vec![0; length.div_ceil(64)],
    };
    let referenceRemaining = (refBases.len() as i32).wrapping_sub(refStart);
    if readLength.wrapping_sub(readStart) >= maxIndelSize && referenceRemaining >= maxIndelSize {
        let secondaryReadBreakPosition = readLength.wrapping_sub(maxIndelSize);
        let (bases, qualities) = alignedRead()?;
        let readBases = bases.as_ref();
        let readQualities = qualities.as_ref();
        let alignedLength = readBases.len() as i32;
        if alignedLength.wrapping_sub(readStart) > maxIndelSize {
            let referenceEnd = referenceRemaining.wrapping_add(readStart).wrapping_add(1);
            let referenceWasShorter = alignedLength >= referenceEnd;
            let lastReadBaseToMarkAsIndelRelevant =
                alignedLength.min(referenceEnd).wrapping_sub(maxIndelSize);
            let baselineMisMatchSums = calculateBaselineMMQualities(
                readBases,
                readQualities,
                readStart,
                refBases,
                refStart,
            )?;
            for indelSize in 1..=maxIndelSize {
                for insertion in [false, true] {
                    traverseEndOfReadForIndelMismatches(
                        |index| informativeBases.set(index),
                        readStart,
                        readBases,
                        readQualities,
                        lastReadBaseToMarkAsIndelRelevant,
                        secondaryReadBreakPosition,
                        refStart,
                        refBases,
                        &baselineMisMatchSums,
                        indelSize,
                        insertion,
                    )?;
                }
            }
            if lastReadBaseToMarkAsIndelRelevant <= secondaryReadBreakPosition {
                informativeBases.flip_prefix(lastReadBaseToMarkAsIndelRelevant)?;
                if referenceWasShorter {
                    let bit = lastReadBaseToMarkAsIndelRelevant.wrapping_sub(1);
                    let index = usize::try_from(bit)
                        .map_err(|_| IndelEvidenceError::NegativeBitIndex(bit))?;
                    informativeBases.words[index / 64] &= !(1 << (index % 64));
                }
            } else {
                informativeBases.flip_prefix(secondaryReadBreakPosition.wrapping_add(1))?;
            }
        }
    }
    let value = informativeBases.get(readStart)?;
    *cachedResult = Some(informativeBases);
    Ok(value)
}

/// The reference-aligned offset corresponding to this pileup position.
#[allow(non_snake_case)]
pub fn getCigarModifiedOffset<R: crate::pileup_element::PileupRead + ?Sized>(
    p: &crate::pileup_element::PileupElement<'_, R>,
) -> Result<i32, crate::pileup_element::CigarIndexError> {
    let read = p.getRead();
    let mut offset = if p.getCurrentCigarElement().consumes_reference_bases
        || p.getCurrentCigarElement().operator == b'S'
    {
        p.getOffsetInCurrentCigar()
    } else {
        0
    };
    for i in 0..p.getCurrentCigarOffset() {
        let element = read.getCigarElement(i)?;
        if element.consumes_reference_bases || element.operator == b'S' {
            offset = offset.wrapping_add(element.length);
        }
    }
    Ok(offset)
}

pub const MAX_N_INDEL_INFORMATIVE_READS: i32 = 40;

/// The IDL attribute is transient and belongs to the underlying read, across pileups.
pub trait IndelPileupRead: crate::pileup_element::PileupRead {
    fn with_indel_cache(
        &self,
        decision: impl FnOnce(&mut Option<IndelInformativeBases>) -> Result<bool, IndelEvidenceError>,
    ) -> Result<bool, IndelEvidenceError>;
    fn read_length(&self) -> Result<i32, IndelEvidenceError>;
    fn aligned_bases_and_qualities(
        &self,
    ) -> Result<crate::alignment_utils::AlignedBases<'_>, IndelEvidenceError>;
}

#[derive(Debug, PartialEq, Eq)]
pub enum PileupEvidenceError {
    Cigar(crate::pileup_element::CigarIndexError),
    Read(IndelEvidenceError),
}

impl From<crate::pileup_element::CigarIndexError> for PileupEvidenceError {
    fn from(e: crate::pileup_element::CigarIndexError) -> Self {
        Self::Cigar(e)
    }
}

impl From<IndelEvidenceError> for PileupEvidenceError {
    fn from(e: IndelEvidenceError) -> Self {
        Self::Read(e)
    }
}

/// Traverse in pileup order and retain the read's IDL cache after each decision.
#[allow(non_snake_case)]
pub fn calcNReadsWithNoPlausibleIndelsReads<'a, R: IndelPileupRead + ?Sized + 'a>(
    pileup: impl IntoIterator<Item = crate::pileup_element::PileupElement<'a, R>>,
    pileupOffsetIntoRef: i32,
    reference: &[u8],
    maxIndelSize: i32,
) -> Result<i32, PileupEvidenceError> {
    let mut n_informative = 0;
    for p in pileup {
        if p.isBeforeDeletionStart()? || p.isBeforeInsertion()? || p.isDeletion() {
            continue;
        }
        let offset = getCigarModifiedOffset(&p)?;
        let read = p.getRead();
        let informative = read.with_indel_cache(|cache| {
            readHasNoPlausibleIdealsOfSizeWithLength(
                cache,
                || read.read_length(),
                offset,
                reference,
                pileupOffsetIntoRef,
                maxIndelSize,
                true,
                || read.aligned_bases_and_qualities(),
            )
        })?;
        if informative {
            n_informative += 1;
            if n_informative > MAX_N_INDEL_INFORMATIVE_READS {
                return Ok(MAX_N_INDEL_INFORMATIVE_READS);
            }
        }
    }
    Ok(n_informative)
}

pub(crate) use active_region::BASE_QUAL_THRESHOLD;
mod active_region {
    use crate::{
        alignment_utils::{countHighQualitySoftClips, AlignmentError},
        math_utils::RunningAverage,
        pileup_element::{CigarIndexError, PileupElement, PileupReadBases, PileupReadQualities},
        quality_utils::qual_to_error_prob_log10,
        read_pileup::ReadPileup,
        ref_vs_any_result::RefVsAnyResult,
    };
    pub(crate) const BASE_QUAL_THRESHOLD: i8 = 6;
    const HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD: i8 = 28;
    fn bounds(e: CigarIndexError) -> AlignmentError {
        AlignmentError::ArrayIndexOutOfBounds(e.to_string())
    }

    // Keep a single accumulation loop. Both backends supply the same ordered
    // log10 operations, including the Jacobian correction lookup.
    pub trait ReferenceMath {
        fn log10(&self, x: f64) -> f64;
        fn check(&self) -> Result<(), &'static str>;
        fn approximateLog10SumLog10(&self, a: f64, b: f64) -> f64;
    }

    pub struct NativeMath;

    impl ReferenceMath for NativeMath {
        fn log10(&self, x: f64) -> f64 {
            crate::qual_quantizer::log10(x)
        }
        fn check(&self) -> Result<(), &'static str> {
            Ok(())
        }
        fn approximateLog10SumLog10(&self, a: f64, b: f64) -> f64 {
            crate::math_utils_native::approximateLog10SumLog10(a, b)
        }
    }

    pub type RefVsAnyModel = ConfidenceModel<NativeMath>;

    impl RefVsAnyModel {
        pub fn new(refModelDeletionQuality: i8, flowBasedModel: bool) -> Self {
            let math = crate::genotype_gvcfs_native::genotypingMath();
            let qualToProbLog10 = std::array::from_fn(|q| {
                // Use the exact quality table for the ordinary SAM range.
                let error = crate::quality_utils_bqsr::ERROR_PROB
                    .get(q)
                    .copied()
                    .unwrap_or_else(|| (math.pow10)(q as f64 / -10.0));
                NativeMath.log10(1.0 - error)
            });
            Self {
                refModelDeletionQuality,
                flowBasedModel,
                log10: NativeMath,
                log10OneThird: -NativeMath.log10(3.0),
                qualToProbLog10,
                log10Copies: vec![f64::NEG_INFINITY],
            }
        }
    }

    /// Per-thread state. JVM handles, when present, belong to this model.
    pub struct ConfidenceModel<M> {
        refModelDeletionQuality: i8,
        flowBasedModel: bool,
        log10: M,
        log10OneThird: f64,
        qualToProbLog10: [f64; 256],
        log10Copies: Vec<f64>,
    }

    impl<M: ReferenceMath> ConfidenceModel<M> {
        pub fn isAltBeforeAssembly<R: PileupReadBases + ?Sized>(
            element: &PileupElement<R>,
            refBase: u8,
        ) -> Result<bool, CigarIndexError> {
            Ok(element.getBase()? != refBase
                || element.isDeletion()
                || element.isBeforeDeletionStart()?
                || element.isAfterDeletionEnd()?
                || element.isBeforeInsertion()?
                || element.isAfterInsertion()?
                || element.isNextToSoftClip()?)
        }
        pub fn isAltAfterAssembly<R: PileupReadBases + ?Sized>(
            element: &PileupElement<R>,
            refBase: u8,
        ) -> Result<bool, CigarIndexError> {
            Ok(element.getBase()? != refBase || element.isDeletion())
        }

        fn getDeletionQuality<R: PileupReadBases + PileupReadQualities + ?Sized>(
            &self,
            element: &PileupElement<R>,
            refBase: u8,
            notInIsActive: bool,
        ) -> Result<i8, CigarIndexError> {
            if self.flowBasedModel && notInIsActive {
                let read = element.getRead();
                let next = element.getOffset().wrapping_add(1);
                if read.getBase(next)? == refBase {
                    return read.getBaseQuality(next);
                }
            }
            Ok(self.refModelDeletionQuality)
        }

        pub fn calcGenotypeLikelihoodsOfRefVsAny<
            R: PileupReadBases + PileupReadQualities + ?Sized,
        >(
            &mut self,
            ploidy: i32,
            pileup: &ReadPileup<R>,
            refBase: u8,
            minBaseQual: i8,
            hqSoftClips: Option<&mut RunningAverage>,
            altReadWeight: f64,
        ) -> Result<RefVsAnyResult, AlignmentError> {
            self.refVsAny::<false, R, AlignmentError>(
                ploidy,
                pileup,
                refBase,
                minBaseQual,
                hqSoftClips,
                altReadWeight,
                |_| Ok(true),
            )
        }

        /// Ordinary reference calls with useSoftClippedBases=true. Callers
        /// excluding original soft clips require the os/oe tag checks instead.
        pub fn calcGenotypeLikelihoodsAfterAssembly<
            R: PileupReadBases + PileupReadQualities + ?Sized,
        >(
            &mut self,
            ploidy: i32,
            pileup: &ReadPileup<R>,
            refBase: u8,
        ) -> Result<RefVsAnyResult, AlignmentError> {
            self.refVsAny::<true, R, AlignmentError>(
                ploidy,
                pileup,
                refBase,
                BASE_QUAL_THRESHOLD,
                None,
                1.0,
                |_| Ok(true),
            )
        }

        #[allow(clippy::too_many_arguments)]
        pub(super) fn refVsAny<
            const REALIGNED: bool,
            R: PileupReadBases + PileupReadQualities + ?Sized,
            E: From<AlignmentError>,
        >(
            &mut self,
            ploidy: i32,
            pileup: &ReadPileup<R>,
            refBase: u8,
            minBaseQual: i8,
            mut hqSoftClips: Option<&mut RunningAverage>,
            altReadWeight: f64,
            mut keep: impl FnMut(&R) -> Result<bool, E>,
        ) -> Result<RefVsAnyResult, E> {
            let mut result = RefVsAnyResult::new(ploidy.wrapping_add(1))
                .map_err(|m| AlignmentError::IllegalArgument(m.into()))?;
            if ploidy < 0 {
                return Err(AlignmentError::IllegalArgument("negative ploidy".into()).into());
            }
            while self.log10Copies.len() <= ploidy as usize {
                self.log10Copies
                    .push(self.log10.log10(self.log10Copies.len() as f64));
            }
            let mut readCount = 0i32;
            for element in pileup.elements() {
                let qual = if element.isDeletion() {
                    self.getDeletionQuality(element, refBase, REALIGNED)
                        .map_err(bounds)?
                } else {
                    element.getQual().map_err(bounds)?
                };
                if qual <= minBaseQual && (self.flowBasedModel || !element.isDeletion()) {
                    continue;
                }
                if REALIGNED && !keep(element.getRead())? {
                    continue;
                }
                readCount += 1;
                self.applyPileupElementRefVsNonRefLikelihoodAndCount::<REALIGNED, R>(
                    refBase,
                    &mut result,
                    element,
                    qual,
                    hqSoftClips.as_deref_mut(),
                    altReadWeight,
                )?;
            }
            self.log10
                .check()
                .map_err(|m| AlignmentError::IllegalArgument(m.into()))?;
            let denominator = f64::from(readCount) * self.log10Copies[ploidy as usize];
            for value in &mut result.genotypeLikelihoods {
                *value -= denominator
            }
            Ok(result)
        }
        fn applyPileupElementRefVsNonRefLikelihoodAndCount<
            const REALIGNED: bool,
            R: PileupReadBases + PileupReadQualities + ?Sized,
        >(
            &self,
            refBase: u8,
            result: &mut RefVsAnyResult,
            element: &PileupElement<R>,
            qual: i8,
            hqSoftClips: Option<&mut RunningAverage>,
            altReadWeight: f64,
        ) -> Result<(), AlignmentError> {
            let isAlt = if REALIGNED {
                Self::isAltAfterAssembly(element, refBase)
            } else {
                Self::isAltBeforeAssembly(element, refBase)
            }
            .map_err(bounds)?;
            let correct = self.qualToProbLog10[qual as u8 as usize];
            let error = qual_to_error_prob_log10(qual as u8) + self.log10OneThird;
            let (reference, nonRef, weight) = if isAlt {
                result.counts.nonRefDepth += 1;
                (error, correct, altReadWeight)
            } else {
                result.counts.refDepth += 1;
                (correct, error, 1.0)
            };
            let gl = &mut result.genotypeLikelihoods;
            let ploidy = gl.len() - 1;
            let log10Ploidy = self.log10Copies[ploidy];
            gl[0] += weight * (reference + log10Ploidy);
            gl[ploidy] += weight * (nonRef + log10Ploidy);
            for (i, x) in gl.iter_mut().enumerate().take(ploidy).skip(1) {
                *x += weight
                    * self.log10.approximateLog10SumLog10(
                        reference + self.log10Copies[ploidy - i],
                        nonRef + self.log10Copies[i],
                    );
            }
            if isAlt {
                if let Some(acc) = hqSoftClips {
                    if element.isNextToSoftClip().map_err(bounds)? {
                        acc.add(
                            countHighQualitySoftClips(
                                element.getRead(),
                                HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD,
                            )?
                            .into(),
                        );
                    }
                }
            }
            Ok(())
        }
    }

}

pub const ORIGINAL_SOFTCLIP_START_TAG: &str = "os";
pub const ORIGINAL_SOFTCLIP_END_TAG: &str = "oe";
