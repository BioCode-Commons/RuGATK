//! Per-caller HC reference-confidence likelihoods, with the original
//! per-ploidy depth table. No JVM objects or global mutable state.
#![allow(non_snake_case)]

pub use super::active_region::RefVsAnyModel;
use super::{
    calcNReadsWithNoPlausibleIndelsReads, IndelPileupRead, PileupEvidenceError,
    MAX_N_INDEL_INFORMATIVE_READS,
};
use crate::{
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::calculateGQFromPLs,
    math_utils_native::approximateLog10SumLog10,
    pileup_element::PileupElement,
    qual_quantizer::log10,
    quality_utils_bqsr::ERROR_PROB,
    ref_vs_any_result::RefVsAnyResult,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeBuilder, GenotypeLikelihoods, VariantContext, VariantContextBuilder,
    VariantContextError,
};

const INITIAL_INDEL_LK_CACHE_PLOIDY_CAPACITY: usize = 20;
const IDX_HOM_REF: i32 = 0;
// Math.round(INDEL_ERROR_RATE * -10.0) for the fixed -4.5 error rate.
const INDEL_QUAL: usize = 45;
const INDEL_LIKELIHOOD: f64 = -0.1 * INDEL_QUAL as f64;

#[derive(Debug)]
pub enum ConfidenceError {
    Alignment(crate::alignment_utils::AlignmentError),
    Evidence(PileupEvidenceError),
    Failure(Failure),
}

pub struct ReferenceConfidenceModel {
    indelPLCache: Vec<Option<Vec<GenotypeLikelihoods>>>,
}
impl Default for ReferenceConfidenceModel {
    fn default() -> Self {
        Self::new()
    }
}

fn glError(error: impl Into<VariantContextError>) -> Failure {
    let e = error.into();
    Failure(
        3,
        match e.getMessage() {
            Some(message) => format!("{}: {message}", e.className()),
            None => e.className().into(),
        },
    )
}
fn arrayIndex(index: i32, len: usize) -> Failure {
    Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"))
}

impl ReferenceConfidenceModel {
    pub fn new() -> Self {
        Self {
            indelPLCache: std::iter::repeat_with(|| None)
                .take(INITIAL_INDEL_LK_CACHE_PLOIDY_CAPACITY + 1)
                .collect(),
        }
    }

    fn initializeIndelPLCache(&mut self, ploidy: i32) -> HtsResult<&[GenotypeLikelihoods]> {
        let p = usize::try_from(ploidy).map_err(|_| arrayIndex(ploidy, self.indelPLCache.len()))?;
        if p >= self.indelPLCache.len() {
            let n = ploidy.wrapping_shl(1);
            let len = usize::try_from(n)
                .map_err(|_| Failure(3, format!("java.lang.NegativeArraySizeException: {n}")))?;
            self.indelPLCache
                .try_reserve_exact(len - self.indelPLCache.len())
                .map_err(|_| Failure(3, "java.lang.OutOfMemoryError: Java heap space".into()))?;
            self.indelPLCache.resize_with(len, || None);
        }
        let row = self
            .indelPLCache
            .get_mut(p)
            .expect("non-negative ploidy within capacity");
        Ok(row.get_or_insert_with(|| {
            let denominator = -log10(f64::from(ploidy));
            let noIndelLikelihood = log10(1.0 - ERROR_PROB[INDEL_QUAL]);
            // The expression inside Java's depth multiplication depends only
            // on copy count and ploidy. Evaluate each in the original order.
            let mut terms = Vec::with_capacity(p + 1);
            terms.push(noIndelLikelihood);
            for altCount in 1..=ploidy {
                let reference = noIndelLikelihood + log10(f64::from(ploidy - altCount));
                let alternate = INDEL_LIKELIHOOD + log10(f64::from(altCount));
                terms.push(approximateLog10SumLog10(reference, alternate) + denominator);
            }
            let mut result = Vec::with_capacity(MAX_N_INDEL_INFORMATIVE_READS as usize + 1);
            result.push(GenotypeLikelihoods::fromLog10Likelihoods(vec![0.0; p + 1]));
            for depth in 1..=MAX_N_INDEL_INFORMATIVE_READS {
                let values = terms
                    .iter()
                    .map(|&term| f64::from(depth) * term)
                    .collect::<Vec<_>>();
                result.push(GenotypeLikelihoods::fromLog10Likelihoods(values));
            }
            result
        }))
    }

    pub fn getIndelPLs(
        &mut self,
        ploidy: i32,
        nInformativeReads: i32,
    ) -> HtsResult<&GenotypeLikelihoods> {
        let n = nInformativeReads.min(MAX_N_INDEL_INFORMATIVE_READS);
        let row = self.initializeIndelPLCache(ploidy)?;
        row.get(n as usize).ok_or_else(|| arrayIndex(n, row.len()))
    }

    fn getGQForHomRef(gl: &GenotypeLikelihoods) -> HtsResult<f64> {
        GenotypeLikelihoods::getGQLog10FromLikelihoods(
            IDX_HOM_REF,
            gl.getAsVector().map_err(glError)?,
        )
        .map_err(glError)
    }

    pub fn getGLwithWorstGQ<'g>(
        gl1: &'g GenotypeLikelihoods,
        gl2: &'g GenotypeLikelihoods,
    ) -> HtsResult<&'g GenotypeLikelihoods> {
        Ok(if Self::getGQForHomRef(gl1)? > Self::getGQForHomRef(gl2)? {
            gl1
        } else {
            gl2
        })
    }

    /// Calculate the SNP cap before examining the pileup. This preserves
    /// the transient per-read indel cache and the order of failures.
    pub fn doIndelRefConfCalc<'a, R: IndelPileupRead + ?Sized + 'a>(
        &mut self,
        ploidy: i32,
        reference: &[u8],
        pileup: impl IntoIterator<Item = PileupElement<'a, R>>,
        refOffset: i32,
        indelInformativeDepthIndelSize: i32,
        homRefCalc: &mut RefVsAnyResult,
    ) -> Result<(), ConfidenceError> {
        self.doIndelRefConfCalcWithDepth(ploidy, homRefCalc, || {
            calcNReadsWithNoPlausibleIndelsReads(
                pileup,
                refOffset,
                reference,
                indelInformativeDepthIndelSize,
            )
        })
    }

    pub fn doIndelRefConfCalcWithDepth(
        &mut self,
        ploidy: i32,
        homRefCalc: &mut RefVsAnyResult,
        count: impl FnOnce() -> Result<i32, PileupEvidenceError>,
    ) -> Result<(), ConfidenceError> {
        let snpGLs = GenotypeLikelihoods::fromLog10Likelihoods(
            homRefCalc.getGenotypeLikelihoodsCappedByHomRefLikelihood(),
        );
        let n = count().map_err(ConfidenceError::Evidence)?;
        let indelGLs = self
            .getIndelPLs(ploidy, n)
            .map_err(ConfidenceError::Failure)?;
        let selected =
            Self::getGLwithWorstGQ(indelGLs, &snpGLs).map_err(ConfidenceError::Failure)?;
        homRefCalc.finalPhredScaledGenotypeLikelihoods = selected
            .getAsPLs()
            .map_err(|e| ConfidenceError::Failure(glError(e)))?
            .expect("fromLog10Likelihoods always has a vector");
        Ok(())
    }

    /// A single post-assembly HC reference call, with the ordinary soft-clip
    /// policy and no population priors. The two caches are per caller, not
    /// rebuilt for each base. The full pileup is retained for the indel test.
    #[allow(clippy::too_many_arguments)]
    pub fn makeReferenceConfidenceVariantContext<
        R: IndelPileupRead + PileupReadBases + PileupReadQualities + ?Sized,
    >(
        &mut self,
        snps: &mut RefVsAnyModel,
        ploidy: i32,
        reference: &[u8],
        sampleName: &str,
        globalRefOffset: i32,
        pileup: &crate::read_pileup::ReadPileup<R>,
        contig: &str,
        start: i32,
        offset: i32,
        indelInformativeDepthIndelSize: i32,
    ) -> Result<VariantContext, ConfidenceError> {
        self.makeReferenceSite(
            ploidy,
            reference,
            sampleName,
            globalRefOffset,
            pileup,
            contig,
            start,
            offset,
            indelInformativeDepthIndelSize,
            |base| {
                snps.calcGenotypeLikelihoodsAfterAssembly(ploidy, pileup, base)
                    .map_err(ConfidenceError::Alignment)
            },
        )
    }

    /// With --override-fragment-softclip-check only the SNP evidence is
    /// restricted to the saved alignment. Indels use the unfiltered pileup.
    #[allow(clippy::too_many_arguments)]
    pub fn makeReferenceConfidenceVariantContextWithoutSoftClips(
        &mut self,
        snps: &mut RefVsAnyModel,
        ploidy: i32,
        reference: &[u8],
        sampleName: &str,
        globalRefOffset: i32,
        pileup: &crate::read_pileup::ReadPileup<ReferenceRead<'_, OriginalSoftClipBounds>>,
        contig: &str,
        start: i32,
        offset: i32,
        indelInformativeDepthIndelSize: i32,
    ) -> Result<VariantContext, ConfidenceError> {
        self.makeReferenceSite(
            ploidy,
            reference,
            sampleName,
            globalRefOffset,
            pileup,
            contig,
            start,
            offset,
            indelInformativeDepthIndelSize,
            |base| snps.calcGenotypeLikelihoodsWithoutSoftClips(ploidy, pileup, base, start),
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn makeReferenceSite<R: IndelPileupRead + PileupReadBases + PileupReadQualities + ?Sized>(
        &mut self,
        ploidy: i32,
        reference: &[u8],
        sampleName: &str,
        globalRefOffset: i32,
        pileup: &crate::read_pileup::ReadPileup<R>,
        contig: &str,
        start: i32,
        offset: i32,
        indelInformativeDepthIndelSize: i32,
        calculate: impl FnOnce(u8) -> Result<RefVsAnyResult, ConfidenceError>,
    ) -> Result<VariantContext, ConfidenceError> {
        let refOffset = offset.wrapping_add(globalRefOffset);
        let refBase = *reference
            .get(refOffset as usize)
            .ok_or_else(|| ConfidenceError::Failure(arrayIndex(refOffset, reference.len())))?;
        let mut result = calculate(refBase)?;
        let refAllele =
            Allele::createByte(refBase, true).map_err(|e| ConfidenceError::Failure(glError(e)))?;
        let position = i64::from(start);
        let mut vcb = VariantContextBuilder::withLocation(
            "HC",
            contig,
            position,
            position,
            [refAllele.clone(), Allele::NON_REF_ALLELE],
        );
        let copies = usize::try_from(ploidy).map_err(|_| {
            ConfidenceError::Failure(Failure(
                3,
                "java.lang.IllegalArgumentException: ploidy cannot be negative".into(),
            ))
        })?;
        let mut gb = GenotypeBuilder::withAlleles(sampleName, vec![refAllele; copies]);
        gb.AD(result.counts.getAD());
        gb.DP(result.counts.getDP());

        self.doIndelRefConfCalc(
            ploidy,
            reference,
            pileup.elements().iter().copied(),
            refOffset,
            indelInformativeDepthIndelSize,
            &mut result,
        )?;
        Self::addGenotypeData(&result, &mut gb).map_err(ConfidenceError::Failure)?;
        vcb.genotypeList([gb.into_genotype()]);
        vcb.makeOwned()
            .map_err(|e| ConfidenceError::Failure(glError(e)))
    }

    pub fn addGenotypeData(result: &RefVsAnyResult, gb: &mut GenotypeBuilder) -> HtsResult<()> {
        let pls = &result.finalPhredScaledGenotypeLikelihoods;
        gb.PLFromSlice(pls);
        gb.GQ(calculateGQFromPLs(pls)?);
        Ok(())
    }
}

use super::{IndelEvidenceError, IndelInformativeBases};
use crate::{
    alignment_utils::{self, AlignedBases},
    cigar_utils::CigarElement,
    pileup_element::{CigarIndexError, PileupRead, PileupReadBases, PileupReadQualities},
};
use std::cell::RefCell;

/// One view per post-assembly read, shared by all its pileup elements.
/// Bases, qualities and CIGAR stay fixed for this reference block. A new
/// block must create fresh views or clear the per-read IDL state first.
pub struct ReferenceRead<'r, Bounds = ()> {
    bounds: Bounds,
    bases: &'r [u8],
    qualities: &'r [u8],
    cigar: &'r [CigarElement],
    indelInformativeBases: RefCell<Option<IndelInformativeBases>>,
}
impl<'r> ReferenceRead<'r> {
    pub fn new(bases: &'r [u8], qualities: &'r [u8], cigar: &'r [CigarElement]) -> Self {
        Self {
            bases,
            qualities,
            cigar,
            bounds: (),
            indelInformativeBases: RefCell::new(None),
        }
    }
    pub fn withOriginalSoftClipBounds(
        self,
        start: Option<i32>,
        end: Option<i32>,
    ) -> ReferenceRead<'r, OriginalSoftClipBounds> {
        ReferenceRead {
            bases: self.bases,
            qualities: self.qualities,
            cigar: self.cigar,
            indelInformativeBases: self.indelInformativeBases,
            bounds: OriginalSoftClipBounds { start, end },
        }
    }
}

impl<Bounds> ReferenceRead<'_, Bounds> {
    pub(crate) fn alignment(&self) -> (&[CigarElement], i32) {
        (self.cigar, self.bases.len() as i32)
    }

    /// calculateRefConfidence clears IDL on the input sample's reads,
    /// including those shared by consecutive low-complexity blocks.
    pub fn clearIndelInformativeBases(&mut self) {
        *self.indelInformativeBases.get_mut() = None;
    }
}

impl<Bounds> PileupRead for ReferenceRead<'_, Bounds> {
    fn numCigarElements(&self) -> i32 {
        self.cigar.numCigarElements()
    }
    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError> {
        self.cigar.getCigarElement(index)
    }
}
impl<Bounds> PileupReadBases for ReferenceRead<'_, Bounds> {
    fn getBase(&self, offset: i32) -> Result<u8, CigarIndexError> {
        self.bases
            .get(offset as usize)
            .copied()
            .ok_or(CigarIndexError {
                index: offset,
                size: self.bases.len(),
            })
    }
}
impl<Bounds> PileupReadQualities for ReferenceRead<'_, Bounds> {
    fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError> {
        self.qualities
            .get(offset as usize)
            .map(|&q| q as i8)
            .ok_or(CigarIndexError {
                index: offset,
                size: self.qualities.len(),
            })
    }
}
impl<Bounds> IndelPileupRead for ReferenceRead<'_, Bounds> {
    fn with_indel_cache(
        &self,
        decision: impl FnOnce(&mut Option<IndelInformativeBases>) -> Result<bool, IndelEvidenceError>,
    ) -> Result<bool, IndelEvidenceError> {
        let mut cache = self
            .indelInformativeBases
            .try_borrow_mut()
            .map_err(|_| IndelEvidenceError::ReadAccess)?;
        decision(&mut cache)
    }
    fn read_length(&self) -> Result<i32, IndelEvidenceError> {
        Ok(self.bases.len() as i32)
    }
    fn aligned_bases_and_qualities(&self) -> Result<AlignedBases<'_>, IndelEvidenceError> {
        alignment_utils::getBasesAndBaseQualitiesAlignedOneToOne(
            self.bases,
            self.qualities,
            self.cigar,
        )
        .map_err(|_| IndelEvidenceError::ReadAccess)
    }
}

/// Original os/oe integer tags saved when AssemblyBasedCallerUtils reverts
/// soft clips. The ordinary read view doesn't store these. A missing tag only
/// fails if the corresponding getter is reached in the SNP quality loop.
pub struct OriginalSoftClipBounds {
    start: Option<i32>,
    end: Option<i32>,
}
impl ReferenceRead<'_, OriginalSoftClipBounds> {
    pub fn getOriginalSoftStart(&self) -> HtsResult<i32> {
        self.bounds.start.ok_or_else(|| Failure(3,
            "org.broadinstitute.hellbender.exceptions.GATKException: Attempt to read soft clip start that was not saved".into()))
    }
    pub fn getOriginalSoftEnd(&self) -> HtsResult<i32> {
        self.bounds.end.ok_or_else(|| Failure(3,
            "org.broadinstitute.hellbender.exceptions.GATKException: Attempt to read soft clip end that was not saved".into()))
    }
}

impl From<crate::alignment_utils::AlignmentError> for ConfidenceError {
    fn from(error: crate::alignment_utils::AlignmentError) -> Self {
        Self::Alignment(error)
    }
}

impl RefVsAnyModel {
    pub fn calcGenotypeLikelihoodsWithoutSoftClips(
        &mut self,
        ploidy: i32,
        pileup: &crate::read_pileup::ReadPileup<ReferenceRead<'_, OriginalSoftClipBounds>>,
        refBase: u8,
        pileupStart: i32,
    ) -> Result<RefVsAnyResult, ConfidenceError> {
        self.refVsAny::<true, _, ConfidenceError>(
            ploidy,
            pileup,
            refBase,
            super::active_region::BASE_QUAL_THRESHOLD,
            None,
            1.0,
            |read| {
                Ok(read
                    .getOriginalSoftStart()
                    .map_err(ConfidenceError::Failure)?
                    <= pileupStart
                    && read
                        .getOriginalSoftEnd()
                        .map_err(ConfidenceError::Failure)?
                        >= pileupStart)
            },
        )
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "region.rs"]
mod region;
#[cfg(not(feature = "htsjdk-jni"))]
pub use region::ReferenceConfidenceRegion;

pub fn getVCFHeaderLines() -> HtsResult<Vec<ruhtsjdk::htsjdk::variant::vcf::VCFMetadataLine>> {
    use crate::gatk_vcf_constants::{
        NON_REF_SYMBOLIC_ALLELE_NAME, SYMBOLIC_ALLELE_DEFINITION_HEADER_TAG,
    };
    use ruhtsjdk::htsjdk::variant::vcf::VCFSimpleHeaderLine;
    let line = VCFSimpleHeaderLine::new(
        SYMBOLIC_ALLELE_DEFINITION_HEADER_TAG,
        NON_REF_SYMBOLIC_ALLELE_NAME,
        "Represents any possible alternative allele not already represented at this location by REF and ALT",
    ).map_err(|e| Failure(3, e.to_string()))?;
    Ok(vec![line.into()])
}

impl ReferenceConfidenceModel {
    /// The alignment offset is measured from the start of the full reference
    /// window, while the CIGAR spans only the region's own padded interval.
    #[cfg(not(feature = "htsjdk-jni"))]
    pub fn createReferenceHaplotype(
        activeRegionPaddedSpan: &crate::simple_interval::SimpleInterval,
        refBases: &[u8],
        paddedReferenceLoc: &crate::simple_interval::SimpleInterval,
    ) -> HtsResult<crate::haplotype_native::Haplotype> {
        let alignmentStart = activeRegionPaddedSpan
            .getStart()
            .wrapping_sub(paddedReferenceLoc.getStart());
        if alignmentStart < 0 {
            return Err(crate::queryname_sam::exception(
                "java.lang.IllegalStateException",
                format!("Bad alignment start in createReferenceHaplotype {alignmentStart}"),
            ));
        }
        let mut refHaplotype = crate::haplotype_native::Haplotype::new(refBases, true)?;
        refHaplotype.setGenomeLocation(activeRegionPaddedSpan.clone());
        refHaplotype.setAlignmentStartHapwrtRef(alignmentStart);
        refHaplotype.setCigar(&[crate::cigar_utils::operation(b'M', refHaplotype.getBases().len() as i32)])?;
        Ok(refHaplotype)
    }
}
