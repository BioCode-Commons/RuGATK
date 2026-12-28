//! HaplotypeCaller reference confidence before and after realignment.
#![allow(non_snake_case)]

#[cfg(feature = "jvm-free")]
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

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub use active_region::ConfidenceError;
#[cfg(feature = "jdk-math")]
pub use active_region::ReferenceConfidenceModel;

#[cfg(any(feature = "jdk-math", feature = "jvm-free"))]
mod active_region {
    #[cfg(feature = "jdk-math")]
    use crate::{math_utils::Log10Math, pairhmm::jdk_math::JdkMath, quality_utils::qual_to_prob_log10};
    use crate::{
        alignment_utils::{countHighQualitySoftClips, AlignmentError},
        math_utils::RunningAverage,
        pileup_element::{CigarIndexError, PileupElement, PileupReadBases, PileupReadQualities},
        quality_utils::qual_to_error_prob_log10,
        read_pileup::ReadPileup,
        ref_vs_any_result::RefVsAnyResult,
        reference_confidence_result::ReferenceConfidenceResult,
    };
    pub(super) const BASE_QUAL_THRESHOLD: i8 = 6;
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

    #[cfg(feature = "jdk-math")]
    impl ReferenceMath for Log10Math<'_> {
        fn log10(&self, x: f64) -> f64 {
            self.ops.log10(x)
        }
        fn check(&self) -> Result<(), &'static str> {
            self.ops.check()
        }
        fn approximateLog10SumLog10(&self, a: f64, b: f64) -> f64 {
            Log10Math::approximateLog10SumLog10(self, a, b)
        }
    }

    #[cfg(feature = "jdk-math")]
    pub type ReferenceConfidenceModel<'vm> = ConfidenceModel<Log10Math<'vm>>;

    #[cfg(feature = "jvm-free")]
    pub struct NativeMath;

    #[cfg(feature = "jvm-free")]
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

    #[cfg(feature = "jvm-free")]
    pub type RefVsAnyModel = ConfidenceModel<NativeMath>;

    #[cfg(feature = "jvm-free")]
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
                diploidSums: Some(Vec::new()),
                siteGLs: None,
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                indelPLCache: None,
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                indelScores: Vec::new(),
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                siteMethods: confidence::SiteMethods::default(),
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
        #[cfg(feature = "jvm-free")]
        diploidSums: Option<Vec<Option<f64>>>,
        #[cfg(feature = "jvm-free")]
        pub(super) siteGLs: Option<(
            i32,
            ruhtsjdk::htsjdk::variant::variantcontext::GenotypeLikelihoods,
        )>,
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        indelPLCache: Option<(i32, jni::objects::GlobalRef)>,
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        indelScores: Vec<Option<confidence::IndelTable>>,
        #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
        siteMethods: confidence::SiteMethods,
    }
    #[cfg(feature = "jdk-math")]
    impl<'vm> ReferenceConfidenceModel<'vm> {
        pub fn new(
            math: JdkMath<'vm>,
            refModelDeletionQuality: i8,
            flowBasedModel: bool,
        ) -> Result<Self, &'static str> {
            let qualToProbLog10 = std::array::from_fn(|q| qual_to_prob_log10(q as u8, &math));
            let log10OneThird = -math.log10(3.0);
            math.check()?;
            Ok(Self {
                refModelDeletionQuality,
                flowBasedModel,
                log10: Log10Math::new(math),
                log10OneThird,
                qualToProbLog10,
                log10Copies: vec![f64::NEG_INFINITY],
                #[cfg(feature = "jvm-free")]
                diploidSums: None,
                #[cfg(feature = "jvm-free")]
                siteGLs: None,
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                indelPLCache: None,
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                indelScores: Vec::new(),
                #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
                siteMethods: confidence::SiteMethods::default(),
            })
        }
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
            hqSoftClips: Option<&mut RunningAverage>,
            altReadWeight: f64,
            keep: impl FnMut(&R) -> Result<bool, E>,
        ) -> Result<RefVsAnyResult, E> {
            let mut result = RefVsAnyResult::new(ploidy.wrapping_add(1))
                .map_err(|m| AlignmentError::IllegalArgument(m.into()))?;
            result.counts = self.refVsAnyInto::<REALIGNED, R, E>(
                ploidy,
                pileup,
                refBase,
                minBaseQual,
                hqSoftClips,
                altReadWeight,
                keep,
                &mut result.genotypeLikelihoods,
            )?;
            Ok(result)
        }

        // Public calls own the entire result. A native reference site needs
        // only depths and a zeroed GL slice of length ploidy + 1.
        #[allow(clippy::too_many_arguments)]
        pub(super) fn refVsAnyInto<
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
            gl: &mut [f64],
        ) -> Result<ReferenceConfidenceResult, E> {
            let mut counts = ReferenceConfidenceResult::default();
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
                    &mut counts,
                    gl,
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
            for value in gl {
                *value -= denominator
            }
            Ok(counts)
        }
        #[allow(clippy::too_many_arguments)]
        fn applyPileupElementRefVsNonRefLikelihoodAndCount<
            const REALIGNED: bool,
            R: PileupReadBases + PileupReadQualities + ?Sized,
        >(
            &mut self,
            refBase: u8,
            counts: &mut ReferenceConfidenceResult,
            gl: &mut [f64],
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
                counts.nonRefDepth += 1;
                (error, correct, altReadWeight)
            } else {
                counts.refDepth += 1;
                (correct, error, 1.0)
            };
            let ploidy = gl.len() - 1;
            let log10Ploidy = self.log10Copies[ploidy];
            gl[0] += weight * (reference + log10Ploidy);
            gl[ploidy] += weight * (nonRef + log10Ploidy);
            let log10 = &self.log10;
            let copies = &self.log10Copies;
            let contribution = |i: usize| {
                log10.approximateLog10SumLog10(reference + copies[ploidy - i], nonRef + copies[i])
            };
            // For two copies the sole heterozygote has fixed operands for
            // this quality and ref/alt orientation. Keep the weight and the
            // ordered addition outside the cache, even for repeated reads.
            #[cfg(feature = "jvm-free")]
            let cached = self.diploidSums.as_mut().filter(|_| ploidy == 2).map(|sums| {
                let index = 2 * usize::from(qual as u8) + usize::from(isAlt);
                if index >= sums.len() {
                    sums.resize(index + 1, None);
                }
                *sums[index].get_or_insert_with(|| contribution(1))
            });
            #[cfg(not(feature = "jvm-free"))]
            let cached: Option<f64> = None;
            if let Some(value) = cached {
                gl[1] += weight * value;
            } else {
                for (i, x) in gl.iter_mut().enumerate().take(ploidy).skip(1) {
                    *x += weight * contribution(i);
                }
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
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    mod confidence {
        use super::super::{
            calcNReadsWithNoPlausibleIndelsReads, IndelPileupRead, PileupEvidenceError,
            MAX_N_INDEL_INFORMATIVE_READS,
        };
        use super::*;
        use crate::{
            gatk_exception::GATKException,
            gatk_variant_context_utils::calculateGQFromPLs,
            instance_method::invoke,
            java_stack_trace::Site,
            reference_types::{Failure, HtsResult},
            sam_record_read::Attributes,
        };
        use jni::{
            objects::{GlobalRef, JIntArray, JMethodID, JObject, JObjectArray, JStaticFieldID, JStaticMethodID, JValue},
            signature::{JavaType, ReturnType},
            JNIEnv,
        };

        const GL: &str = "htsjdk/variant/variantcontext/GenotypeLikelihoods";
        const INITIAL_INDEL_LK_CACHE_PLOIDY_CAPACITY: i32 = 20;
        const INDEL_ERROR_RATE: f64 = -4.5;
        const IDX_HOM_REF: i32 = 0;

        use ruhtsjdk::htsjdk::variant::variantcontext::GenotypeLikelihoods;

        // Only private, reference-capped rows use Rust. Exposing a Java
        // likelihood vector permanently transfers authority to that live cache.
        pub(super) struct IndelTable {
            factors: Vec<f64>,
            rows: Vec<Option<IndelRow>>,
        }

        struct IndelRow {
            gq: f64,
            gl: GenotypeLikelihoods,
            pls: Option<Vec<i32>>,
        }

        impl IndelRow {
            fn getAsPLs(&mut self) -> &Vec<i32> {
                let gl = &self.gl;
                self.pls.get_or_insert_with(|| {
                    gl.getAsPLs().expect("numeric indel likelihoods")
                        .expect("present indel likelihood vector")
                })
            }
        }

        fn homRefGQ(values: &[f64]) -> f64 {
            GenotypeLikelihoods::getGQLog10FromLikelihoods(IDX_HOM_REF, Some(values))
                .expect("nonempty reference-capped likelihoods")
        }

        fn snpPLs(capped: Vec<f64>) -> Vec<i32> {
            GenotypeLikelihoods::fromLog10Likelihoods(capped)
                .getAsPLs()
                .expect("numeric genotype likelihoods")
                .expect("present likelihood vector")
        }

        #[derive(Debug)]
        pub enum ConfidenceError {
            Evidence(PileupEvidenceError),
            Alignment(AlignmentError),
            Runtime(Failure),
        }

        impl From<Failure> for ConfidenceError {
            fn from(error: Failure) -> Self {
                Self::Runtime(error)
            }
        }
        impl From<jni::errors::Error> for ConfidenceError {
            fn from(error: jni::errors::Error) -> Self {
                Self::Runtime(error.into())
            }
        }

        fn likelihoods<'j>(env: &mut JNIEnv<'j>, values: &[f64]) -> HtsResult<JObject<'j>> {
            let raw = env.auto_local(env.new_double_array(values.len() as i32)?);
            env.set_double_array_region(&raw, 0, values)?;
            Ok(env
                .call_static_method(
                    GL,
                    "fromLog10Likelihoods",
                    "([D)Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                    &[(&*raw).into()],
                )?
                .l()?)
        }

        enum Position<'a> {
            Locatable(&'a JObject<'a>),
            Known(&'a jni::objects::JString<'a>, i32),
        }

        // Retain only class handles, their IDs and the immutable source string.
        // Every list, array, builder and resulting record belongs to a single site.
        // Resolve lazily so failures occur at the same point as the first call.
        #[derive(Default)]
        pub(super) struct SiteMethods {
            allele: Option<(GlobalRef, JStaticMethodID)>,
            nonRef: Option<JStaticFieldID>,
            asList: Option<(GlobalRef, JStaticMethodID)>,
            source: Option<GlobalRef>,
            variantBuilder: Option<(GlobalRef, JMethodID)>,
            genotypeBuilder: Option<(GlobalRef, JMethodID)>,
            genotype: Option<GlobalRef>,
        }

        fn cached<T>(
            slot: &mut Option<T>,
            resolve: impl FnOnce() -> jni::errors::Result<T>,
        ) -> jni::errors::Result<&T> {
            Ok(match slot {
                Some(value) => value,
                None => slot.insert(resolve()?),
            })
        }

        fn constructor<'a>(
            slot: &'a mut Option<(GlobalRef, JMethodID)>,
            env: &mut JNIEnv,
            name: &str,
            signature: &str,
        ) -> jni::errors::Result<&'a (GlobalRef, JMethodID)> {
            cached(slot, || {
                let class = env.find_class(name)?;
                let id = env.get_method_id(&class, "<init>", signature)?;
                Ok((env.new_global_ref(class)?, id))
            })
        }

        fn site(method: &'static str, line: i32) -> Site {
            Site::new(
                "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceModel",
                method, "ReferenceConfidenceModel.java", line,
            )
        }

        impl From<AlignmentError> for ConfidenceError {
            fn from(error: AlignmentError) -> Self {
                Self::Alignment(error)
            }
        }

        impl ReferenceConfidenceModel<'_> {
            pub fn getOriginalSoftStart(env: &mut JNIEnv, record: &JObject) -> HtsResult<i32> {
                Self::originalPosition(
                    env,
                    record,
                    super::super::ORIGINAL_SOFTCLIP_START_TAG,
                    "getOriginalSoftStart",
                    449,
                    "Attempt to read soft clip start that was not saved",
                )
            }

            pub fn getOriginalSoftEnd(env: &mut JNIEnv, record: &JObject) -> HtsResult<i32> {
                Self::originalPosition(
                    env,
                    record,
                    super::super::ORIGINAL_SOFTCLIP_END_TAG,
                    "getOriginalSoftEnd",
                    457,
                    "Attempt to read soft clip end that was not saved",
                )
            }

            fn originalPosition(
                env: &mut JNIEnv,
                record: &JObject,
                tag: &str,
                method: &'static str,
                line: i32,
                missing: &str,
            ) -> HtsResult<i32> {
                env.with_local_frame(12, |env| {
                    let mut read = Attributes::new(env,record);
                    if !read.hasAttribute(Some(tag)).map_err(|e| site(method,line).propagates(env,e))? {
                        return Err(site(method,line+1).native(
                            GATKException::new(missing.to_owned()).into_failure()));
                    }
                    let value = Attributes::new(env,record).getAttributeAsInteger(tag)
                        .map_err(|e| site(method,line+3).propagates(env,e))?;
                    value.ok_or_else(|| site(method,line+3).native(Failure(3,
                        "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"org.broadinstitute.hellbender.utils.read.GATKRead.getAttributeAsInteger(String)\" is null".into())))
                })
            }

            /// Only the SNP evidence is restricted to the original alignment.
            /// The indel calculation still uses the complete pileup.
            pub fn calcGenotypeLikelihoodsWithoutSoftClips<
                Bounds: super::super::OriginalSoftClipBounds + ?Sized,
                R: PileupReadBases + PileupReadQualities + ?Sized,
            >(
                &mut self,
                env: &mut JNIEnv,
                ploidy: i32,
                pileup: &ReadPileup<R>,
                refBase: u8,
                pileupStart: i32,
                record: impl Fn(&R) -> &Bounds,
            ) -> Result<RefVsAnyResult, ConfidenceError> {
                self.refVsAny::<true, R, ConfidenceError>(
                    ploidy,
                    pileup,
                    refBase,
                    BASE_QUAL_THRESHOLD,
                    None,
                    1.0,
                    |read| {
                        let sam = record(read);
                        let keep = (|| -> HtsResult<bool> {
                            Ok(sam.getOriginalSoftStart(env)? <= pileupStart
                                && sam.getOriginalSoftEnd(env)? >= pileupStart)
                        })()
                        .map_err(|e| {
                            let method = "calcGenotypeLikelihoodsOfRefVsAny";
                            let e = site(method, 424).propagates(env, e);
                            site(method, 445).propagates(env, e)
                        })?;
                        Ok(keep)
                    },
                )
            }
        }

        impl ReferenceConfidenceModel<'_> {
            fn privateIndelRow(
                &mut self,
                ploidy: i32,
                depth: i32,
            ) -> HtsResult<Option<&mut IndelRow>> {
                if self.indelPLCache.is_some()
                    || !(1..=INITIAL_INDEL_LK_CACHE_PLOIDY_CAPACITY).contains(&ploidy)
                    || depth < 0
                    || self.log10Copies.len() <= ploidy as usize
                {
                    return Ok(None);
                }
                let p = ploidy as usize;
                if self.indelScores.len() <= p {
                    self.indelScores.resize_with(p + 1, || None);
                }
                if self.indelScores[p].is_none() {
                    // refVsAny already evaluated Math.log10 for every copy
                    // count. Preserve the original order inside each product.
                    const QUAL: u8 = (INDEL_ERROR_RATE * -10.0) as u8; // exactly 45
                    let noIndel = self.qualToProbLog10[usize::from(QUAL)];
                    let indel = qual_to_error_prob_log10(QUAL);
                    let denominator = -self.log10Copies[p];
                    let mut factors = Vec::with_capacity(p + 1);
                    factors.push(noIndel);
                    for alt in 1..=p {
                        let r = noIndel + self.log10Copies[p - alt];
                        let a = indel + self.log10Copies[alt];
                        factors.push(self.log10.approximateLog10SumLog10(r, a) + denominator);
                    }
                    self.log10.ops.check()?;
                    // Keep normalization and unusual floating inputs on the
                    // original HTSJDK path. The accepted rows need subtraction only.
                    if !factors.iter().all(|&x| x.is_finite() && x <= noIndel) {
                        return Ok(None);
                    }
                    let rows = std::iter::repeat_with(|| None)
                        .take(MAX_N_INDEL_INFORMATIVE_READS as usize + 1)
                        .collect();
                    self.indelScores[p] = Some(IndelTable { factors, rows });
                }
                let table = self.indelScores[p].as_mut().expect("initialized indel table");
                let n = depth.min(MAX_N_INDEL_INFORMATIVE_READS);
                let factors = &table.factors;
                Ok(Some(table.rows[n as usize].get_or_insert_with(|| {
                    // The depth-zero row is positive zero, not 0 * a negative log.
                    let values = if n == 0 {
                        vec![0.0; p + 1]
                    } else {
                        factors.iter().map(|&x| f64::from(n) * x).collect()
                    };
                    IndelRow {
                        gq: homRefGQ(&values),
                        gl: GenotypeLikelihoods::fromLog10Likelihoods(values),
                        pls: None,
                    }
                })))
            }

            /// Keep the HTSJDK arrays attached to the model's JVM. Populate a
            /// complete row before publishing it, including depth zero.
            fn initializeIndelPLCache<'j>(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
            ) -> HtsResult<JObjectArray<'j>> {
                let cache = &mut self.indelPLCache;
                if cache.is_none() {
                    let length = INITIAL_INDEL_LK_CACHE_PLOIDY_CAPACITY + 1;
                    let table = env.new_object_array(
                        length,
                        "[Lhtsjdk/variant/variantcontext/GenotypeLikelihoods;",
                        JObject::null(),
                    )?;
                    let table = env.auto_local(table);
                    *cache = Some((length, env.new_global_ref(&table)?));
                    self.indelScores.clear();
                }
                let (capacity, table) = cache.as_mut().unwrap();
                if *capacity <= ploidy {
                    let length = ploidy << 1;
                    let grown = env
                        .call_static_method(
                            "java/util/Arrays",
                            "copyOf",
                            "([Ljava/lang/Object;I)[Ljava/lang/Object;",
                            &[table.as_obj().into(), length.into()],
                        )?
                        .l()?;
                    let grown = env.auto_local(grown);
                    *table = env.new_global_ref(&grown)?;
                    *capacity = length;
                }
                let table: &JObjectArray = table.as_obj().into();
                let cached = env.get_object_array_element(table, ploidy)?;
                if !cached.is_null() {
                    return Ok(cached.into());
                }
                let qual = env
                    .call_static_method(
                        "java/lang/Math",
                        "round",
                        "(D)J",
                        &[(INDEL_ERROR_RATE * -10.0).into()],
                    )?
                    .j()? as u8;
                let no_indel = self.qualToProbLog10[usize::from(qual)];
                let indel = qual_to_error_prob_log10(qual);
                let denominator = -self.log10.ops.log10(f64::from(ploidy));
                self.log10.ops.check()?;
                let row =
                    env.new_object_array(MAX_N_INDEL_INFORMATIVE_READS + 1, GL, JObject::null())?;
                let row = env.auto_local(row);
                let mut pls = vec![0.0; ploidy as usize + 1];
                for depth in 0..=MAX_N_INDEL_INFORMATIVE_READS {
                    if depth > 0 {
                        pls[0] = f64::from(depth) * no_indel;
                        for alt in 1..=ploidy {
                            let r = no_indel + self.log10.ops.log10(f64::from(ploidy - alt));
                            let a = indel + self.log10.ops.log10(f64::from(alt));
                            pls[alt as usize] = f64::from(depth)
                                * (self.log10.approximateLog10SumLog10(r, a) + denominator);
                        }
                        self.log10.ops.check()?;
                    }
                    let gl = likelihoods(env, &pls)?;
                    let gl = env.auto_local(gl);
                    env.set_object_array_element(&row, depth, &gl)?;
                }
                env.set_object_array_element(table, ploidy, &row)?;
                Ok(row.forget())
            }

            fn indelPLCache<'j>(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                n: i32,
            ) -> HtsResult<JObject<'j>> {
                let row = self.initializeIndelPLCache(env, ploidy)?;
                let row = env.auto_local(row);
                Ok(env.get_object_array_element(&row, n)?)
            }

            pub fn getIndelPLs<'j>(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                nInformativeReads: i32,
            ) -> HtsResult<JObject<'j>> {
                self.indelPLCache(
                    env,
                    ploidy,
                    if nInformativeReads > MAX_N_INDEL_INFORMATIVE_READS {
                        MAX_N_INDEL_INFORMATIVE_READS
                    } else {
                        nInformativeReads
                    },
                )
            }

            fn getGQForHomRef(env: &mut JNIEnv, gl: &JObject) -> HtsResult<f64> {
                let vector = invoke!(env, gl, "getAsVector", "()[D", &[])?.l()?;
                let vector = env.auto_local(vector);
                Ok(env
                    .call_static_method(
                        GL,
                        "getGQLog10FromLikelihoods",
                        "(I[D)D",
                        &[IDX_HOM_REF.into(), (&*vector).into()],
                    )?
                    .d()?)
            }

            pub fn getGLwithWorstGQ<'a, 'j>(
                env: &mut JNIEnv,
                gl1: &'a JObject<'j>,
                gl2: &'a JObject<'j>,
            ) -> HtsResult<&'a JObject<'j>> {
                Ok(
                    if Self::getGQForHomRef(env, gl1)? > Self::getGQForHomRef(env, gl2)? {
                        gl1
                    } else {
                        gl2
                    },
                )
            }

            /// Build the ordinary HC record before any posterior-prior adjustment.
            /// This overload uses original soft-clipped bases; os/oe filtering is
            /// a separate mode. The returned local reference belongs to the caller.
            #[allow(clippy::too_many_arguments)]
            pub fn makeReferenceConfidenceVariantContext<
                'j,
                R: IndelPileupRead + PileupReadBases + PileupReadQualities + ?Sized,
            >(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                reference: &[u8],
                sampleName: &jni::objects::JString,
                globalRefOffset: i32,
                pileup: &ReadPileup<R>,
                curPos: &JObject,
                offset: i32,
                indelInformativeDepthIndelSize: i32,
            ) -> Result<JObject<'j>, ConfidenceError> {
                self.makeReferenceSite(
                    env,
                    ploidy,
                    reference,
                    sampleName,
                    globalRefOffset,
                    pileup,
                    Position::Locatable(curPos),
                    offset,
                    indelInformativeDepthIndelSize,
                    |model, _, base| {
                        Ok(model.calcGenotypeLikelihoodsAfterAssembly(ploidy, pileup, base)?)
                    },
                )
            }

            /// Current pileup coordinates supplied by the traversal. The record
            /// accessor is used only when originally soft-clipped bases are excluded.
            #[allow(clippy::too_many_arguments)]
            pub fn makeReferenceConfidenceVariantContextAt<
                'j,
                Bounds: super::super::OriginalSoftClipBounds + ?Sized,
                R: IndelPileupRead + PileupReadBases + PileupReadQualities + ?Sized,
            >(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                reference: &[u8],
                sampleName: &jni::objects::JString,
                globalRefOffset: i32,
                pileup: &ReadPileup<R>,
                contig: &jni::objects::JString,
                start: i32,
                offset: i32,
                indelInformativeDepthIndelSize: i32,
                useSoftClippedBases: bool,
                record: impl Fn(&R) -> &Bounds,
            ) -> Result<JObject<'j>, ConfidenceError> {
                self.makeReferenceSite(
                    env,
                    ploidy,
                    reference,
                    sampleName,
                    globalRefOffset,
                    pileup,
                    Position::Known(contig, start),
                    offset,
                    indelInformativeDepthIndelSize,
                    |model, env, base| {
                        if useSoftClippedBases {
                            Ok(model.calcGenotypeLikelihoodsAfterAssembly(ploidy, pileup, base)?)
                        } else {
                            model.calcGenotypeLikelihoodsWithoutSoftClips(
                                env, ploidy, pileup, base, start, record,
                            )
                        }
                    },
                )
            }

            #[allow(clippy::too_many_arguments)]
            fn makeReferenceSite<
                'j,
                R: IndelPileupRead + PileupReadBases + PileupReadQualities + ?Sized,
            >(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                reference: &[u8],
                sampleName: &jni::objects::JString,
                globalRefOffset: i32,
                pileup: &ReadPileup<R>,
                position: Position<'_>,
                offset: i32,
                indelInformativeDepthIndelSize: i32,
                calculate: impl FnOnce(
                    &mut Self,
                    &mut JNIEnv,
                    u8,
                ) -> Result<RefVsAnyResult, ConfidenceError>,
            ) -> Result<JObject<'j>, ConfidenceError> {
                const ALLELE: &str = "htsjdk/variant/variantcontext/Allele";
                const GT: &str = "htsjdk/variant/variantcontext/Genotype";
                let refOffset = offset.wrapping_add(globalRefOffset);
                let refBase = *reference.get(refOffset as usize).ok_or_else(|| Failure(3,format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {refOffset} out of bounds for length {}", reference.len()
                )))?;
                let mut result = calculate(self, env, refBase).map_err(|error| match error {
                    ConfidenceError::Runtime(e) => ConfidenceError::Runtime(
                        site("makeReferenceConfidenceVariantContext", 280).propagates(env, e),
                    ),
                    other => other,
                })?;
                env.with_local_frame_returning_local(32, |env| {
                    let methods = &mut self.siteMethods;
                    let (allele_class, create) = cached(&mut methods.allele, || {
                        let class = env.find_class(ALLELE)?;
                        let id = env.get_static_method_id(
                            &class, "create", "(BZ)Lhtsjdk/variant/variantcontext/Allele;",
                        )?;
                        Ok((env.new_global_ref(class)?, id))
                    })?;
                    // SAFETY: create is the pinned Allele.create(byte, boolean) returning Allele.
                    let allele = unsafe {
                        env.call_static_method_unchecked(
                            allele_class, *create, ReturnType::Object,
                            &[JValue::Byte(refBase as i8).as_jni(), JValue::Bool(1).as_jni()],
                        )?
                    }.l()?;
                    let non_ref_field = cached(&mut methods.nonRef, || {
                        env.get_static_field_id(allele_class, "NON_REF_ALLELE", "Lhtsjdk/variant/variantcontext/Allele;")
                    })?;
                    let non_ref = env.get_static_field_unchecked(
                        allele_class, *non_ref_field, JavaType::Object(String::new()),
                    )?.l()?;
                    let alleles = env.new_object_array(2, allele_class, JObject::null())?;
                    env.set_object_array_element(&alleles,0,&allele)?;
                    env.set_object_array_element(&alleles,1,&non_ref)?;
                    let (arrays, as_list) = cached(&mut methods.asList, || {
                        let class = env.find_class("java/util/Arrays")?;
                        let id = env.get_static_method_id(
                            &class, "asList", "([Ljava/lang/Object;)Ljava/util/List;",
                        )?;
                        Ok((env.new_global_ref(class)?, id))
                    })?;
                    // SAFETY: the fresh Allele[] is an Object[] and Arrays.asList returns a List.
                    let list = unsafe {
                        env.call_static_method_unchecked(
                            arrays, *as_list, ReturnType::Object, &[JValue::Object(&alleles).as_jni()],
                        )?
                    }.l()?;
                    let source = cached(&mut methods.source, || {
                        let source = env.new_string("HC")?;
                        env.new_global_ref(source)
                    })?;
                    let local;
                    let (contig,start,stop): (&JObject,i32,i32) = match position {
                        Position::Known(contig,start) => (contig.as_ref(),start,start),
                        Position::Locatable(curPos) => {
                            local = invoke!(env, curPos,"getContig","()Ljava/lang/String;",&[])?.l()?;
                            let start = invoke!(env, curPos,"getStart","()I",&[])?.i()?;
                            let stop = invoke!(env, curPos,"getStart","()I",&[])?.i()?;
                            (&local,start,stop)
                        }
                    };
                    let (class, init) = constructor(
                        &mut methods.variantBuilder, env, "htsjdk/variant/variantcontext/VariantContextBuilder",
                        "(Ljava/lang/String;Ljava/lang/String;JJLjava/util/Collection;)V",
                    )?;
                    // SAFETY: source and contig are strings, the two coordinates are
                    // Java longs, and the final argument is the new List above.
                    let vcb = unsafe {
                        env.new_object_unchecked(class, *init, &[
                            JValue::Object(source.as_obj()).as_jni(),
                            JValue::Object(contig).as_jni(),
                            JValue::Long(i64::from(start)).as_jni(),
                            JValue::Long(i64::from(stop)).as_jni(),
                            JValue::Object(&list).as_jni(),
                        ])?
                    };
                    let homo = crate::gatk_variant_context_utils::homozygousAlleleList(env,&allele,ploidy)?;
                    let (class, init) = constructor(
                        &mut methods.genotypeBuilder, env, "htsjdk/variant/variantcontext/GenotypeBuilder",
                        "(Ljava/lang/String;Ljava/util/List;)V",
                    )?;
                    // SAFETY: this constructor takes a String and the per-site allele List.
                    let gb = unsafe {
                        env.new_object_unchecked(class, *init, &[
                            JValue::Object(sampleName).as_jni(),
                            JValue::Object(&homo).as_jni(),
                        ])?
                    };
                    let ad = env.new_int_array(2)?;
                    env.set_int_array_region(&ad,0,&result.counts.getAD())?;
                    invoke!(env, &gb,"AD","([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[(&ad).into()])?;
                    invoke!(env, &gb,"DP","(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",&[result.counts.getDP().into()])?;
                    let pls = self.doIndelRefConfCalcWithPLs(
                        env, ploidy, reference, pileup, refOffset, indelInformativeDepthIndelSize, &mut result,
                    )?;
                    let pls = match pls {
                        Some(array) => array,
                        None => Self::plArray(env, &result)?,
                    };
                    Self::addGenotypeDataWithPLs(env, &result, &gb, &pls)?;
                    let gt_class = cached(&mut self.siteMethods.genotype, || {
                        let class = env.find_class(GT)?;
                        env.new_global_ref(class)
                    })?;
                    let genotypes = env.new_object_array(1, gt_class, JObject::null())?;
                    let gt=invoke!(env, &gb,"make","()Lhtsjdk/variant/variantcontext/Genotype;",&[])?.l()?;
                    env.set_object_array_element(&genotypes,0,&gt)?;
                    let b=invoke!(env, &vcb,"genotypes","([Lhtsjdk/variant/variantcontext/Genotype;)Lhtsjdk/variant/variantcontext/VariantContextBuilder;",&[(&genotypes).into()])?.l()?;
                    Ok(invoke!(env, &b,"make","()Lhtsjdk/variant/variantcontext/VariantContext;",&[])?.l()?)
                })
            }

            #[allow(clippy::too_many_arguments)]
            pub fn doIndelRefConfCalc<R: IndelPileupRead + PileupReadBases + ?Sized>(
                &mut self,
                env: &mut JNIEnv,
                ploidy: i32,
                reference: &[u8],
                pileup: &ReadPileup<R>,
                refOffset: i32,
                indelInformativeDepthIndelSize: i32,
                result: &mut RefVsAnyResult,
            ) -> Result<(), ConfidenceError> {
                env.with_local_frame(16, |env| {
                    let _ = self.doIndelRefConfCalcWithPLs(
                        env, ploidy, reference, pileup, refOffset, indelInformativeDepthIndelSize, result,
                    )?;
                    Ok(())
                })
            }

            // Return the original int[] if HTSJDK produced it. On the private
            // Rust path only the builder, not the calculation, needs an array.
            #[allow(clippy::too_many_arguments)]
            fn doIndelRefConfCalcWithPLs<'j, R: IndelPileupRead + PileupReadBases + ?Sized>(
                &mut self,
                env: &mut JNIEnv<'j>,
                ploidy: i32,
                reference: &[u8],
                pileup: &ReadPileup<R>,
                refOffset: i32,
                indelInformativeDepthIndelSize: i32,
                result: &mut RefVsAnyResult,
            ) -> Result<Option<JIntArray<'j>>, ConfidenceError> {
                let capped = result.getGenotypeLikelihoodsCappedByHomRefLikelihood();
                // Leave malformed, empty and non-finite inputs on the original path.
                // A valid SNP vector is capped at the reference value, so HTSJDK
                // uses subtraction alone and never normalizes these likelihoods.
                let java_snp = if !(1..i32::MAX).contains(&ploidy)
                    || capped.len() != ploidy as usize + 1
                    || !capped.iter().all(|x| x.is_finite())
                {
                    Some(likelihoods(env, &capped)?)
                } else {
                    None
                };
                let depth = calcNReadsWithNoPlausibleIndelsReads(
                    pileup.elements().iter().copied(),
                    refOffset,
                    reference,
                    indelInformativeDepthIndelSize,
                )
                .map_err(ConfidenceError::Evidence)?;
                if java_snp.is_none() {
                    if let Some(row) = self.privateIndelRow(ploidy, depth)? {
                        // A tie, including opposite signed zeroes, selects SNP.
                        if row.gq > homRefGQ(&capped) {
                            result.finalPhredScaledGenotypeLikelihoods.clone_from(row.getAsPLs());
                        } else {
                            result.finalPhredScaledGenotypeLikelihoods = snpPLs(capped);
                        }
                        return Ok(None);
                    }
                }
                let indel = self.getIndelPLs(env, ploidy, depth)?;
                let worst = if let Some(snp) = &java_snp {
                    Self::getGLwithWorstGQ(env, &indel, snp)?
                } else if Self::getGQForHomRef(env, &indel)? > homRefGQ(&capped) {
                    &indel
                } else {
                    let values = snpPLs(capped);
                    let array = env.new_int_array(values.len() as i32)?;
                    env.set_int_array_region(&array, 0, &values)?;
                    result.finalPhredScaledGenotypeLikelihoods = values;
                    return Ok(Some(array));
                };
                let pls =
                    JIntArray::from(invoke!(env, worst, "getAsPLs", "()[I", &[])?.l()?);
                let values = &mut result.finalPhredScaledGenotypeLikelihoods;
                values.resize(env.get_array_length(&pls)? as usize, 0);
                env.get_int_array_region(&pls, 0, values)?;
                Ok(Some(pls))
            }

            fn plArray<'j>(
                env: &mut JNIEnv<'j>,
                result: &RefVsAnyResult,
            ) -> HtsResult<JIntArray<'j>> {
                let values = &result.finalPhredScaledGenotypeLikelihoods;
                let array = env.new_int_array(values.len() as i32)?;
                env.set_int_array_region(&array, 0, values)?;
                Ok(array)
            }

            pub fn addGenotypeData(
                env: &mut JNIEnv,
                result: &RefVsAnyResult,
                gb: &JObject,
            ) -> HtsResult<()> {
                env.with_local_frame(8, |env| {
                    let array = Self::plArray(env, result)?;
                    Self::addGenotypeDataWithPLs(env, result, gb, &array)
                })
            }

            fn addGenotypeDataWithPLs(
                env: &mut JNIEnv,
                result: &RefVsAnyResult,
                gb: &JObject,
                array: &JIntArray,
            ) -> HtsResult<()> {
                invoke!(
                    env,
                    gb,
                    "PL",
                    "([I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[array.into()],
                )?;
                let gq = calculateGQFromPLs(&result.finalPhredScaledGenotypeLikelihoods)?;
                invoke!(
                    env,
                    gb,
                    "GQ",
                    "(I)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
                    &[gq.into()],
                )?;
                Ok(())
            }
        }
    }

    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    pub use confidence::ConfidenceError;
}

#[cfg(feature = "htsjdk-jni")]
pub fn createReferenceHaplotype(
    env: &mut jni::JNIEnv,
    activeRegion: &crate::assembly_region::AssemblyRegion,
    refBases: &[u8],
    paddedReferenceLoc: &crate::simple_interval::SimpleInterval,
) -> crate::reference_types::HtsResult<crate::haplotype::Haplotype> {
    let start = activeRegion.getPaddedSpan().getStart() - paddedReferenceLoc.getStart();
    if start < 0 {
        return Err(crate::reference_types::Failure(3,format!("java.lang.IllegalStateException: Bad alignment start in createReferenceHaplotype {start}")));
    }
    let mut h = crate::haplotype::Haplotype::new(env, refBases, true)?;
    h.setGenomeLocation(activeRegion.getPaddedSpan().clone());
    h.setAlignmentStartHapwrtRef(start);
    h.setCigar(&[crate::cigar_utils::operation(
        b'M',
        h.getBases().len() as i32,
    )])?;
    Ok(h)
}

pub const ORIGINAL_SOFTCLIP_START_TAG: &str = "os";
pub const ORIGINAL_SOFTCLIP_END_TAG: &str = "oe";

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub use traversal::{OriginalSoftClipBounds, ReferenceConfidenceRegion, ReferenceHaplotypes};
#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub(crate) use traversal::ReferenceRead;

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
mod traversal {
    use super::{
        ConfidenceError, IndelEvidenceError, IndelInformativeBases, IndelPileupRead,
        ReferenceConfidenceModel,
    };
    use crate::{
        alignment_utils::{self, AlignedBases},
        assembly_based_caller_utils::getPileupsOverReference,
        assembly_region::AssemblyRegion,
        called_haplotypes::CalledHaplotypeSet,
        gatk_variant_context_utils::{getOverlappingVariantContext, VariantContextSpan},
        genotyping_data::sampleError,
        haplotype::Haplotype,
        instance_method::invoke,
        locus_iterator_by_state::LocusRead,
        ploidy_model::PloidyModel,
        reference_types::{Failure, HtsResult},
        sample_list::SampleList,
        simple_interval::SimpleInterval,
    };
    use jni::{
        objects::{GlobalRef, JObject, JString},
        JNIEnv,
    };
    use std::cell::{Cell, RefCell};

    /// The two getters remain separate. A start past the current position
    /// suppresses access to the end tag, including any error from that lookup.
    pub trait OriginalSoftClipBounds {
        fn getOriginalSoftStart(&self, env: &mut JNIEnv) -> HtsResult<i32>;
        fn getOriginalSoftEnd(&self, env: &mut JNIEnv) -> HtsResult<i32>;
    }

    impl OriginalSoftClipBounds for JObject<'_> {
        fn getOriginalSoftStart(&self, env: &mut JNIEnv) -> HtsResult<i32> {
            ReferenceConfidenceModel::getOriginalSoftStart(env, self)
        }
        fn getOriginalSoftEnd(&self, env: &mut JNIEnv) -> HtsResult<i32> {
            ReferenceConfidenceModel::getOriginalSoftEnd(env, self)
        }
    }

    pub(crate) struct ReferenceRead {
        originalStart: Cell<Option<i32>>,
        originalEnd: Cell<Option<i32>>,
        record: GlobalRef,
        cache: RefCell<Option<IndelInformativeBases>>,
    }
    impl ReferenceRead {
        pub(crate) fn new(record: GlobalRef) -> Self {
            Self {
                record,
                cache: RefCell::new(None),
                originalStart: Cell::new(None),
                originalEnd: Cell::new(None),
            }
        }
    }

    // The os and oe tags are immutable during this traversal. Read each
    // lazily from HTSJDK, keeping only successful lookups for this region.
    impl OriginalSoftClipBounds for ReferenceRead {
        fn getOriginalSoftStart(&self, env: &mut JNIEnv) -> HtsResult<i32> {
            if let Some(start) = self.originalStart.get() {
                return Ok(start);
            }
            let start = self.record.as_obj().getOriginalSoftStart(env)?;
            self.originalStart.set(Some(start));
            Ok(start)
        }
        fn getOriginalSoftEnd(&self, env: &mut JNIEnv) -> HtsResult<i32> {
            if let Some(end) = self.originalEnd.get() {
                return Ok(end);
            }
            let end = self.record.as_obj().getOriginalSoftEnd(env)?;
            self.originalEnd.set(Some(end));
            Ok(end)
        }
    }

    impl IndelPileupRead for LocusRead {
        fn with_indel_cache(
            &self,
            f: impl FnOnce(&mut Option<IndelInformativeBases>) -> Result<bool, IndelEvidenceError>,
        ) -> Result<bool, IndelEvidenceError> {
            let state = self
                .confidence
                .as_ref()
                .ok_or(IndelEvidenceError::ReadAccess)?;
            f(&mut state.cache.borrow_mut())
        }
        fn read_length(&self) -> Result<i32, IndelEvidenceError> {
            Ok(self.bases.len() as i32)
        }
        fn aligned_bases_and_qualities(&self) -> Result<AlignedBases<'_>, IndelEvidenceError> {
            alignment_utils::getBasesAndBaseQualitiesAlignedOneToOne(
                &self.bases,
                &self.quals,
                &self.cigar,
            )
            .map_err(|_| IndelEvidenceError::ReadAccess)
        }
    }

    pub trait ReferenceHaplotypes {
        fn containsReference(&self, reference: &Haplotype) -> bool;
    }

    impl ReferenceHaplotypes for CalledHaplotypeSet {
        fn containsReference(&self, reference: &Haplotype) -> bool {
            self.contains(reference)
        }
    }

    impl ReferenceHaplotypes for [crate::assembly_result::SharedHaplotype] {
        fn containsReference(&self, reference: &Haplotype) -> bool {
            self.iter().any(|h| reference.equals(&h.borrow()))
        }
    }

    use crate::posterior_probabilities_utils::{
        calculatePosteriorProbs, PosteriorProbabilitiesOptions,
    };
    use std::collections::BTreeMap;

    const OPTIONS: PosteriorProbabilitiesOptions = PosteriorProbabilitiesOptions {
        snpPriorDirichlet: crate::homo_sapiens_constants::SNP_HETEROZYGOSITY,
        indelPriorDirichlet: crate::homo_sapiens_constants::INDEL_HETEROZYGOSITY,
        useInputSamplesAlleleCounts: false,
        useMLEAC: true,
        ignoreInputSamplesForMissingResources: true,
        useFlatPriorsForIndels: false,
    };

    struct RegionPriors {
        byStart: BTreeMap<i32, GlobalRef>,
        empty: GlobalRef,
    }

    impl RegionPriors {
        // Index the ordered list once per region. Equal starts and duplicates
        // stay in their original order within each list.
        fn new(env: &mut JNIEnv, priors: &JObject) -> HtsResult<Self> {
            let empty = env.call_static_method(
                "java/util/Collections",
                "emptyList",
                "()Ljava/util/List;",
                &[],
            )?.l()?;
            let empty = env.new_global_ref(empty)?;
            let mut byStart = BTreeMap::new();
            let size = invoke!(env, priors, "size", "()I", &[])?.i()?;
            for i in 0..size {
                env.with_local_frame(8, |env| -> HtsResult<()> {
                    let prior = invoke!(
                        env, priors, "get", "(I)Ljava/lang/Object;", &[i.into()]
                    )?.l()?;
                    let pos = invoke!(env, &prior, "getStart", "()I", &[])?.i()?;
                    let list = match byStart.entry(pos) {
                        std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
                        std::collections::btree_map::Entry::Vacant(e) => {
                            let list = env.new_object("java/util/ArrayList", "()V", &[])?;
                            e.insert(env.new_global_ref(list)?)
                        }
                    };
                    invoke!(env, list.as_obj(), "add", "(Ljava/lang/Object;)Z", &[(&prior).into()])?;
                    Ok(())
                })?;
            }
            Ok(Self { byStart, empty })
        }

        fn getMatchingPriors(&self, position: i32) -> &JObject<'static> {
            self.byStart.get(&position).unwrap_or(&self.empty).as_obj()
        }
    }

    /// Only evidence indices and the sample list are needed from the likelihoods.
    pub struct ReferenceConfidenceRegion<'a, H: ?Sized = CalledHaplotypeSet> {
        pub refHaplotype: &'a Haplotype,
        pub calledHaplotypes: &'a H,
        pub paddedReferenceLoc: &'a SimpleInterval,
        pub activeRegion: &'a AssemblyRegion,
        pub samples: &'a dyn SampleList,
        pub sampleEvidence: &'a [usize],
        pub records: &'a [GlobalRef],
        pub ploidyModel: &'a dyn PloidyModel,
        pub variantCalls: &'a JObject<'a>,
        pub indelInformativeDepthIndelSize: i32,
        pub useSoftClippedBases: bool,
    }

    impl ReferenceConfidenceModel<'_> {
        /// The overload without supporting variants. Offset zero is the first
        /// base of the padded assembly region, not of the full reference window.
        pub fn calculateRefConfidence<'j>(
            &mut self,
            env: &mut JNIEnv<'j>,
            input: ReferenceConfidenceRegion,
        ) -> HtsResult<JObject<'j>> {
            self.calculateRefConfidenceWithPriors(env, input, false, None, 0)
        }

        pub fn calculateRefConfidenceWithPriors<'j, H: ReferenceHaplotypes + ?Sized>(
            &mut self,
            env: &mut JNIEnv<'j>,
            input: ReferenceConfidenceRegion<'_, H>,
            applyPriors: bool,
            VCpriors: Option<&JObject>,
            numRefSamplesForPrior: i32,
        ) -> HtsResult<JObject<'j>> {
            use crate::allele_list::invalid;
            if !input.calledHaplotypes.containsReference(input.refHaplotype) {
                return Err(invalid("calledHaplotypes must contain the refHaplotype"));
            }
            let count = input.samples.numberOfSamples();
            if count != 1 {
                return Err(invalid(format!(
                    "readLikelihoods must contain exactly one sample but it contained {count}"
                )));
            }
            let reference = input.refHaplotype.getBases();
            let active = input.activeRegion;
            let span = active.getSpan();
            if reference.len() != active.getPaddedSpan().size() as usize {
                return Err(invalid(format!(
                    "refHaplotype {} and activeRegion location size {} are different",
                    reference.len(),
                    span.size()
                )));
            }
            if input.indelInformativeDepthIndelSize < 0 {
                return Err(invalid(format!(
                    "indelInformativeDepthIndelSize must be >= 1 but got {}",
                    input.indelInformativeDepthIndelSize
                )));
            }
            let ploidy = input.ploidyModel.samplePloidy(0).map_err(sampleError)?;
            let global = span.getStart() - active.getPaddedSpan().getStart();
            let units = input.samples.getSample(0).map_err(sampleError)?;
            env.with_local_frame_returning_local(24, |env| {
                let chars = env.new_char_array(units.len() as i32)?;
                env.set_char_array_region(&chars, 0, units)?;
                let name = JString::from(env.new_object(
                    "java/lang/String",
                    "([C)V",
                    &[(&chars).into()],
                )?);
                let sample: String = env.get_string(&name)?.into();
                let contig = env.new_string(span.getContig())?;
                let variants = VariantContextSpan::onContig(env, input.variantCalls, &contig)?;
                let priors = if applyPriors {
                    let list = VCpriors.ok_or_else(|| invalid("VCpriors must not be null"))?;
                    Some(RegionPriors::new(env, list)?)
                } else {
                    None
                };
                let results =
                    env.new_object("java/util/ArrayList", "(I)V", &[span.size().into()])?;
                getPileupsOverReference(
                    env,
                    active.getHeader(),
                    span,
                    input.sampleEvidence,
                    input.records,
                    &sample,
                    |env, _, start, pileup| {
                        let overlapping = getOverlappingVariantContext(start, start, &variants);
                        // Only the first base of an overlapping deletion reuses the call.
                        let site;
                        let value = if let Some(call) = overlapping.filter(|v| v.start == start) {
                            call.variant.as_obj()
                        } else {
                            let v = self
                                .makeReferenceConfidenceVariantContextAt(
                                    env,
                                    ploidy,
                                    reference,
                                    &name,
                                    global,
                                    pileup,
                                    &contig,
                                    start,
                                    start - span.getStart(),
                                    input.indelInformativeDepthIndelSize,
                                    input.useSoftClippedBases,
                                    |r| r.confidence.as_deref().expect("reference pileup"),
                                )
                                .map_err(|e| match e {
                                    ConfidenceError::Runtime(f) => f,
                                    ConfidenceError::Alignment(a) => Failure(3, a.to_string()),
                                    ConfidenceError::Evidence(e) => Failure(3, format!("{e:?}")),
                                })?;
                            site = env.auto_local(v);
                            site.as_ref()
                        };
                        let posterior;
                        let value = if let Some(priors) = &priors {
                            // Interior bases of a deletion emit a reference site
                            // but match priors at the overlapping call's start.
                            let pos = overlapping.map_or(start, |call| call.start);
                            let updated = calculatePosteriorProbs(
                                env,
                                value,
                                priors.getMatchingPriors(pos),
                                numRefSamplesForPrior,
                                &OPTIONS,
                            )?;
                            posterior = env.auto_local(updated);
                            posterior.as_ref()
                        } else {
                            value
                        };
                        invoke!(
                            env,
                            &results,
                            "add",
                            "(Ljava/lang/Object;)Z",
                            &[value.into()]
                        )?;
                        Ok(())
                    },
                )?;
                Ok(results)
            })
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
pub fn getVCFHeaderLines<'j>(
    env: &mut jni::JNIEnv<'j>,
) -> crate::reference_types::HtsResult<jni::objects::JObject<'j>> {
    use crate::gatk_vcf_constants::{
        NON_REF_SYMBOLIC_ALLELE_NAME, SYMBOLIC_ALLELE_DEFINITION_HEADER_TAG,
    };
    const NON_REF_ALLELE_DESCRIPTION: &str = concat!(
        "Represents any possible alternative allele not already represented ",
        "at this location by REF and ALT"
    );
    env.with_local_frame_returning_local(8, |env| {
        let lines = env.new_object("java/util/LinkedHashSet", "()V", &[])?;
        let key = env.new_string(SYMBOLIC_ALLELE_DEFINITION_HEADER_TAG)?;
        let name = env.new_string(NON_REF_SYMBOLIC_ALLELE_NAME)?;
        let description = env.new_string(NON_REF_ALLELE_DESCRIPTION)?;
        let line = env.new_object(
            "htsjdk/variant/vcf/VCFSimpleHeaderLine",
            "(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;)V",
            &[(&key).into(), (&name).into(), (&description).into()],
        )?;
        env.call_method(&lines, "add", "(Ljava/lang/Object;)Z", &[(&line).into()])?;
        Ok(lines)
    })
}
