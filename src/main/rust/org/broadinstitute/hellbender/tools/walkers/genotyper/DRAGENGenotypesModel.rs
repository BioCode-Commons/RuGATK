//! Per-locus read data consumed by the BQD and FRD likelihood adjustments.
#![allow(non_snake_case)]
use crate::{
    dragen_mapping_quality_native::mapMappingQualityToPhredLikelihoodScore, failure::HtsResult,
};

#[derive(Clone, Debug)]
pub struct DragenReadContainer {
    indexInLikelihoodsObject: i32,
    reverse: bool,
    baseQuality: Option<i32>,
    mappingQuality: i32,
    phredPFValue: f64,
    missingQuality: Option<(i32, usize)>,
    featherEnd: i32,
}
impl DragenReadContainer {
    /// The evidence index is -1 for reads rejected by the HMM. A missing
    /// offset is separate from a valid (possibly signed) base quality.
    pub fn new(
        indexInLikelihoodsObject: i32,
        reverse: bool,
        baseQuality: Option<i32>,
        mappingQuality: i32,
    ) -> Self {
        Self {
            indexInLikelihoodsObject,
            reverse,
            baseQuality,
            mappingQuality,
            phredPFValue: 0.0,
            missingQuality: None,
            featherEnd: 0,
        }
    }
    pub fn getIndexInLikelihoodsObject(&self) -> i32 {
        self.indexInLikelihoodsObject
    }
    pub fn wasFilteredByHMM(&self) -> bool {
        self.indexInLikelihoodsObject == -1
    }
    pub fn getBaseQuality(&self) -> Option<i32> {
        self.baseQuality
    }
    pub fn isReverseStrand(&self) -> bool {
        self.reverse
    }
    pub fn getPhredPFValue(&self) -> f64 {
        self.phredPFValue
    }
    pub fn setPhredPFValue(&mut self, v: f64) {
        self.phredPFValue = v;
    }
    pub fn getPhredScaledMappingQuality(&self) -> HtsResult<f64> {
        mapMappingQualityToPhredLikelihoodScore(self.mappingQuality)
    }
}

use crate::{
    allele_likelihood_matrix_mapper::AlleleLikelihoodMatrixMapper,
    allele_list::{invalid, AlleleList, AlleleRef},
    dragstr_params::DragstrParams,
    dragstr_reference_analyzer::DragstrReferenceAnalyzer,
    failure::Failure,
    genotype_likelihood_calculator::computeLog10GenotypeLikelihoods,
    genotype_likelihood_calculator_dragen::{calculateBQDLikelihoods, calculateFRDLikelihoods},
    genotyping_data::{sampleError, GenotypingData},
    genotyping_likelihoods::GenotypingLikelihoods,
    genotyping_model::GenotypingModel,
    queryname_sam::sam_error,
    read_utils_native::{getReadIndexForReferenceCoordinate, getSoftEnd, getSoftStart},
    sample_list::SampleList,
};
use ruhtsjdk::htsjdk::{samtools::SAMRecord, variant::variantcontext::GenotypeLikelihoods};
use rupicard_jdk::java::lang::math::max_f64;
use std::cmp::Ordering;

pub const FLAT_SNP_HET_PRIOR: f64 = 34.77;
pub const BQD_HOMOPOLYMER_PHRED_ADJUSTMENT_FACTOR: f64 = 5.0;

/// The active records have the same order as columns of sampleMatrix.
/// HMM-rejected reads remain visible to the base-quality model.
pub struct SampleEvidence<'a> {
    pub sampleEvidence: &'a [SAMRecord],
    pub filteredSampleEvidence: &'a [SAMRecord],
}

pub struct DRAGENGenotypesModel<'a> {
    computeBQD: bool,
    computeFRD: bool,
    allelePadding: i32,
    maxEffectiveDepthAdjustment: i32,
    dragstrParams: Option<&'a DragstrParams>,
    variantCallingSubsetStart: Option<i32>,
    readsBySample: &'a [SampleEvidence<'a>],
}
impl<'a> DRAGENGenotypesModel<'a> {
    pub fn new(
        useBQDModel: bool,
        useFRDModel: bool,
        allelePadding: i32,
        maxEffectiveDepthAdjustment: i32,
        dragstrParams: Option<&'a DragstrParams>,
        variantCallingSubsetStart: Option<i32>,
        readsBySample: &'a [SampleEvidence<'a>],
    ) -> HtsResult<Self> {
        if !(useBQDModel || useFRDModel) {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: DRAGENGenotypesModel is intended for computing BQD/FRD adjustments but both BQD and FRD are disabled, use IndependentSamplesGenotypesModel instead".into()));
        }
        Ok(Self {
            computeBQD: useBQDModel,
            computeFRD: useFRDModel,
            allelePadding,
            maxEffectiveDepthAdjustment,
            dragstrParams,
            variantCallingSubsetStart,
            readsBySample,
        })
    }
}

impl<'a> GenotypingModel for DRAGENGenotypesModel<'a> {
    type DragstrReferenceAnalyzer = DragstrReferenceAnalyzer<'a>;
    fn calculateLikelihoods<'b>(
        &self,
        genotypingAlleles: &'b [AlleleRef],
        data: &GenotypingData<'b>,
        paddedReference: &[u8],
        offsetForRefIntoEvent: i32,
        dragstrs: Option<&Self::DragstrReferenceAnalyzer>,
    ) -> HtsResult<GenotypingLikelihoods<'b>> {
        let api = if let Some(strs) = dragstrs {
            let pos = offsetForRefIntoEvent.wrapping_add(1);
            let period = strs.period(pos)?;
            let repeats = strs.repeatLength(pos)?;
            self.dragstrParams
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
                .api(period, repeats)?
        } else {
            FLAT_SNP_HET_PRIOR
        };
        let permutation = data.permutation(genotypingAlleles)?;
        let mapper = AlleleLikelihoodMatrixMapper::new(&permutation);
        let count = data.numberOfSamples();
        let model = data.ploidyModel();
        let mut likelihoods = Vec::with_capacity(count as usize);
        let mut rows = Vec::with_capacity(genotypingAlleles.len());
        let variantOffset = self
            .variantCallingSubsetStart
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?
            .wrapping_add(self.allelePadding);
        for sampleIndex in 0..count {
            let s = sampleIndex as usize;
            let sample = self
                .readsBySample
                .get(s)
                .ok_or_else(|| invalid("sampleIndex"))?;
            let n = sample.sampleEvidence.len() + sample.filteredSampleEvidence.len();
            let mut forward = Vec::with_capacity(n);
            let mut reverse = Vec::with_capacity(n / 2);
            let active = sample
                .sampleEvidence
                .iter()
                .enumerate()
                .map(|(j, read)| (j as i32, read));
            let filtered = sample.filteredSampleEvidence.iter().map(|read| (-1, read));
            for (index, read) in active.chain(filtered) {
                let c = DragenReadContainer::from_read(read, variantOffset, index)?;
                if c.isReverseStrand() {
                    reverse.push(c)
                } else {
                    forward.push(c)
                }
            }
            sortByFeatherEnd(&mut forward)?;
            sortByFeatherEnd(&mut reverse)?;
            let ploidy = model.samplePloidy(sampleIndex).map_err(sampleError)?;
            let matrix = mapper.mapAlleles(data.readLikelihoods().sampleMatrix(s), &mut rows)?;
            let mut baseline =
                computeLog10GenotypeLikelihoods(ploidy, matrix).map_err(|e| Failure(3, e))?;
            if self.computeBQD {
                let bqd = calculateBQDLikelihoods(
                    ploidy,
                    matrix,
                    genotypingAlleles,
                    &forward,
                    &reverse,
                    paddedReference,
                    offsetForRefIntoEvent,
                )?;
                applyLikelihoodsAdjusmentToBaseline(&mut baseline, "BQD", &bqd)?;
            }
            if self.computeFRD {
                forward.append(&mut reverse);
                let frd = calculateFRDLikelihoods(
                    ploidy,
                    matrix,
                    genotypingAlleles,
                    &baseline,
                    &mut forward,
                    FLAT_SNP_HET_PRIOR,
                    api,
                    self.maxEffectiveDepthAdjustment,
                )?;
                applyLikelihoodsAdjusmentToBaseline(&mut baseline, "FRD", &frd)?;
            }
            likelihoods.push(GenotypeLikelihoods::fromLog10Likelihoods(baseline));
        }
        GenotypingLikelihoods::new(genotypingAlleles, model, likelihoods)
    }
}
fn applyLikelihoodsAdjusmentToBaseline(
    initial: &mut [f64],
    name: &str,
    adjustment: &[f64],
) -> HtsResult<()> {
    if initial.len() != adjustment.len() {
        return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Baseline likelihoods table mismatches in length to {name} likelihoods tabble")));
    }
    for (x, &a) in initial.iter_mut().zip(adjustment) {
        *x = max_f64(*x, a);
    }
    Ok(())
}
impl DragenReadContainer {
    fn from_read(read: &SAMRecord, variantOffset: i32, index: i32) -> HtsResult<Self> {
        let softStart = getSoftStart(read)?;
        let offset = getReadIndexForReferenceCoordinate(
            softStart,
            read.getCigar().map_err(sam_error)?,
            variantOffset,
        )
        .map_or(-1, |p| p.0);
        let reverse = read.getFlags() & 16 != 0;
        let unclippedEnd = if read.getFlags() & 4 != 0
            || read.getReferenceName() == "*"
            || read.getAlignmentStart() == 0
        {
            0
        } else if reverse {
            read.getUnclippedEnd().map_err(sam_error)?
        } else {
            read.getUnclippedStart().map_err(sam_error)?
        };
        let featherEnd = if reverse {
            unclippedEnd
                .wrapping_sub(getSoftEnd(read)?)
                .wrapping_add(read.getReadLength().wrapping_sub(offset))
        } else {
            softStart.wrapping_sub(unclippedEnd).wrapping_add(offset)
        };
        let qualities = read.getBaseQualities().unwrap_or_default();
        let quality = qualities.get(offset as usize).map(|q| i32::from(*q as i8));
        let mq = match read.getMappingQuality() {
            255 => 0,
            n => n,
        };
        let mut item = Self::new(index, reverse, quality, mq);
        item.featherEnd = featherEnd;
        // Java does not dereference qualities until a tie or BQD scoring.
        if offset != -1 && quality.is_none() {
            item.missingQuality = Some((offset, qualities.len()));
        }
        Ok(item)
    }
    pub(crate) fn checkedBaseQuality(&self) -> HtsResult<Option<i32>> {
        if let Some((i, n)) = self.missingQuality {
            return Err(Failure(3,format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {n}")));
        }
        Ok(self.baseQuality)
    }
}

/// Both strand comparators use descending cycle, then ascending signed
/// base quality. Stable ordering preserves the original read order on ties.
fn sortByFeatherEnd(reads: &mut [DragenReadContainer]) -> HtsResult<()> {
    let mut error = None;
    reads.sort_by(|a, b| {
        let order = b.featherEnd.wrapping_sub(a.featherEnd).cmp(&0);
        if order != Ordering::Equal || error.is_some() {
            return order;
        }
        match a.checkedBaseQuality().and_then(|x| {
            b.checkedBaseQuality()
                .map(|y| x.unwrap_or(0).cmp(&y.unwrap_or(0)))
        }) {
            Ok(value) => value,
            Err(e) => {
                error = Some(e);
                Ordering::Equal
            }
        }
    });
    error.map_or(Ok(()), Err)
}
