//! Standard non-DRAGstr read preparation and ordinary likelihood matrices for LOGLESS_CACHING
//! with the standard (non-DRAGstr) indel score imputator.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    failure::{Failure, HtsResult},
    logless_pairhmm_native::Read,
    math_utils::fastRound,
    pairhmm_likelihood_calculation_engine::ReadLikelihoodOptions,
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, HMM_BASE_QUALITIES_TAG},
    pairhmm_native::PairHMM,
    quality_utils::MIN_USABLE_Q_SCORE,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_likelihood_calculation_engine::{findTandemRepeatUnits, MAX_REPEAT_LENGTH},
    read_likelihood_calculation_engine_native::filterPoorlyModeledEvidence,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord, SAMUtils};
use rupicard_jdk::java::lang::math::exp_f64;
use std::sync::Arc;

const MIN_ADJUSTED_QSCORE: i32 = 10;
const INITIAL_QSCORE: f64 = 40.0;

fn invalid(message: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", message)
}

pub struct QualityModifiedRead<S> {
    pub bases: Vec<u8>,
    pub quals: Arc<Vec<u8>>,
    pub insertionGOP: Vec<u8>,
    pub deletionGOP: Vec<u8>,
    pub originalSpan: S,
}

pub(crate) struct ReadScoreModel {
    pub(crate) constantGCP: u8,
    pcrIndelErrorModelCache: Option<[u8; MAX_REPEAT_LENGTH + 1]>,
    baseQualityScoreThreshold: i8,
    disableCapReadQualitiesToMapQ: bool,
    modifySoftclippedBases: bool,
    pub(crate) options: ReadLikelihoodOptions,
}

fn quality_at(a: &mut [u8], index: usize) -> HtsResult<&mut u8> {
    let n = a.len();
    a.get_mut(index).ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {n}"),
        )
    })
}
fn setToFixedValueIfTooLow(currentVal: u8, minQual: i8, fixedQual: i8) -> u8 {
    if (currentVal as i8) < minQual {
        fixedQual as u8
    } else {
        currentVal
    }
}

fn getErrorModelAdjustedQual(repeatLength: usize, rateFactor: f64) -> u8 {
    let x = repeatLength as f64 / (rateFactor * std::f64::consts::PI);
    MIN_ADJUSTED_QSCORE.max(fastRound(INITIAL_QSCORE - exp_f64(x) + 1.0)) as u8
}

fn initializePCRErrorModel(pcrErrorModel: PCRErrorModel) -> Option<[u8; MAX_REPEAT_LENGTH + 1]> {
    pcrErrorModel.hasRateFactor().then(|| {
        std::array::from_fn(|i| getErrorModelAdjustedQual(i, pcrErrorModel.getRateFactor()))
    })
}

fn indel_qualities(read: &SAMRecord, tag: &str, count: usize) -> HtsResult<Vec<u8>> {
    let text = read
        .getStringAttribute(tag)
        .map_err(|e| exception(e.className(), e))?;
    Ok(SAMUtils::fastqToPhred(text)
        .map_err(|e| exception(e.className(), e))?
        .unwrap_or_else(|| vec![45; count]))
}

impl ReadScoreModel {
    pub fn new(
        constantGCP: i8,
        log10globalReadMismappingRate: f64,
        pcrErrorModel: PCRErrorModel,
        baseQualityScoreThreshold: i8,
        disableCapReadQualitiesToMapQ: bool,
        modifySoftclippedBases: bool,
    ) -> HtsResult<Self> {
        if constantGCP < 0 {
            return Err(invalid("gap continuation penalty must be non-negative"));
        }
        if log10globalReadMismappingRate > 0.0 {
            return Err(invalid("log10globalReadMismappingRate must be negative"));
        }
        let pcrIndelErrorModelCache = initializePCRErrorModel(pcrErrorModel);
        if baseQualityScoreThreshold < MIN_USABLE_Q_SCORE {
            return Err(invalid(format!("baseQualityScoreThreshold must be greater than or equal to {MIN_USABLE_Q_SCORE} (QualityUtils.MIN_USABLE_Q_SCORE)")));
        }
        Ok(Self {
            constantGCP: constantGCP as u8,
            pcrIndelErrorModelCache,
            baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ,
            modifySoftclippedBases,
            options: ReadLikelihoodOptions {
                log10globalReadMismappingRate,
                ..ReadLikelihoodOptions::default()
            },
        })
    }
    pub fn applyPCRErrorModel(
        &self,
        readBases: &[u8],
        readInsQuals: &mut [u8],
        readDelQuals: &mut [u8],
    ) -> HtsResult<()> {
        if let Some(cache) = &self.pcrIndelErrorModelCache {
            for i in 1..readBases.len() {
                let limit = cache[findTandemRepeatUnits(readBases, i - 1).1];
                let q = quality_at(readInsQuals, i - 1)?;
                *q = (*q).min(limit);
                let q = quality_at(readDelQuals, i - 1)?;
                *q = (*q).min(limit);
            }
        }
        Ok(())
    }
    fn capMinimumReadQualities(
        &self,
        read: &SAMRecord,
        qualities: &mut [u8],
        ins: &mut [u8],
        del: &mut [u8],
    ) -> HtsResult<()> {
        let mapq = (!self.disableCapReadQualitiesToMapQ && !qualities.is_empty())
            .then(|| read.getMappingQuality());
        for (i, q) in qualities.iter_mut().enumerate() {
            if let Some(cap) = mapq {
                *q = i32::from(*q).min(cap) as u8;
            }
            *q = setToFixedValueIfTooLow(*q, self.baseQualityScoreThreshold, MIN_USABLE_Q_SCORE);
            let x = quality_at(ins, i)?;
            *x = setToFixedValueIfTooLow(*x, MIN_USABLE_Q_SCORE, MIN_USABLE_Q_SCORE);
            let x = quality_at(del, i)?;
            *x = setToFixedValueIfTooLow(*x, MIN_USABLE_Q_SCORE, MIN_USABLE_Q_SCORE);
        }
        Ok(())
    }
    pub(crate) fn modifyReadQualities<S>(
        &self,
        reads: &[SAMRecord],
        span: impl Fn(&SAMRecord) -> HtsResult<S>,
    ) -> HtsResult<Vec<QualityModifiedRead<S>>> {
        let mut result = Vec::with_capacity(reads.len());
        for read in reads {
            let mut clipped;
            let current = if !self.modifySoftclippedBases
                && read.getReadLength() != 0
                && read
                    .getCigar()
                    .map_err(sam_error)?
                    .getCigarElements()
                    .iter()
                    .any(|e| e.getOperator() == CigarOperator::S)
            {
                clipped = read.clone();
                ReadClipper::hardClipSoftClippedBases(&mut clipped)?;
                &clipped
            } else {
                read
            };
            let bases = current.getReadBases().unwrap_or_default();
            let originalSpan = span(read)?;
            let mut quals = current.getBaseQualities().unwrap_or_default().to_vec();
            let mut insertionGOP = indel_qualities(current, "BI", quals.len())?;
            let mut deletionGOP = indel_qualities(current, "BD", quals.len())?;
            self.applyPCRErrorModel(bases, &mut insertionGOP, &mut deletionGOP)?;
            self.capMinimumReadQualities(current, &mut quals, &mut insertionGOP, &mut deletionGOP)?;
            let quals = Arc::new(quals);
            read.setTransientAttribute(HMM_BASE_QUALITIES_TAG, Some(quals.clone()));
            let n = bases.len();
            if quals.len() != n || insertionGOP.len() != n || deletionGOP.len() != n {
                return Err(invalid(format!("Read bases and read quality arrays aren't the same size: Bases: {n} vs Base Q's: {} vs Insert Q's: {} vs Delete Q's: {}.",quals.len(),insertionGOP.len(),deletionGOP.len())));
            }
            result.push(QualityModifiedRead {
                bases: bases.to_vec(),
                quals,
                insertionGOP,
                deletionGOP,
                originalSpan,
            });
        }
        Ok(result)
    }
}
impl ReadScoreModel {
    pub(crate) fn normalizeAndFilter(
        &self,
        result: &mut [SampleEvidenceLikelihoods],
        perSampleReadList: &[&[SAMRecord]],
    ) -> HtsResult<()> {
        let cap = self.options.log10globalReadMismappingRate;
        if result.is_empty() && !(cap < 0.0) {
            return Err(invalid(
                "the minimum reference likelihood fall must be negative",
            ));
        }
        for matrix in result.iter_mut() {
            matrix
                .normalizeLikelihoods(cap, self.options.symmetricallyNormalizeAllelesToReference)?;
        }
        for (matrix, reads) in result.iter_mut().zip(perSampleReadList) {
            filterPoorlyModeledEvidence(matrix, reads, &self.options)?;
        }
        Ok(())
    }
}

pub struct PairHMMLikelihoodCalculationEngine {
    scoring: ReadScoreModel,
    pairHMM: PairHMM,
}
impl PairHMMLikelihoodCalculationEngine {
    pub fn new(
        constantGCP: i8,
        options: ReadLikelihoodOptions,
        pcrErrorModel: PCRErrorModel,
        baseQualityScoreThreshold: i8,
        disableCapReadQualitiesToMapQ: bool,
        modifySoftclippedBases: bool,
    ) -> HtsResult<Self> {
        let mut scoring = ReadScoreModel::new(
            constantGCP,
            options.log10globalReadMismappingRate,
            pcrErrorModel,
            baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ,
            modifySoftclippedBases,
        )?;
        scoring.options = options;
        Ok(Self {
            scoring,
            pairHMM: PairHMM::default(),
        })
    }

    fn initializePairHMM(
        &mut self,
        alleles: &[&[u8]],
        perSampleReadList: &[&[SAMRecord]],
    ) -> HtsResult<()> {
        let readMaxLength = perSampleReadList
            .iter()
            .flat_map(|s| s.iter())
            .map(SAMRecord::getReadLength)
            .max()
            .unwrap_or(0);
        let haplotypeMaxLength = i32::try_from(alleles.iter().map(|a| a.len()).max().unwrap_or(0))
            .map_err(|_| {
                exception(
                    "java.lang.OutOfMemoryError",
                    "Requested array size exceeds VM limit",
                )
            })?;
        self.pairHMM.initialize(readMaxLength, haplotypeMaxLength)
    }

    pub fn modifyReadQualities(
        &self,
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<QualityModifiedRead<()>>> {
        // Only the PD engine requests the original unclipped interval.
        self.scoring.modifyReadQualities(reads, |_| Ok(()))
    }

    fn computeReadLikelihoodsForSample(
        &mut self,
        alleles: &[&[u8]],
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<Vec<f64>>> {
        let prepared = self.modifyReadQualities(reads)?;
        let gcp = vec![
            self.scoring.constantGCP;
            prepared.iter().map(|r| r.bases.len()).max().unwrap_or(0)
        ];
        let input: Vec<_> = prepared
            .iter()
            .map(|r| Read {
                bases: &r.bases,
                quals: &r.quals,
                insertionGOP: &r.insertionGOP,
                deletionGOP: &r.deletionGOP,
                overallGCP: &gcp[..r.bases.len()],
            })
            .collect();
        self.pairHMM.computeLog10Likelihoods(alleles, &input)
    }

    /// Input haplotypes have already passed through IndexedAlleleList.
    /// 4.7.0.0 runs the filter regardless of the filterPoorly argument.
    pub fn computeReadLikelihoods(
        &mut self,
        alleles: &[&[u8]],
        reference: Option<usize>,
        perSampleReadList: &[&[SAMRecord]],
        _filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        self.initializePairHMM(alleles, perSampleReadList)?;
        let mut result = Vec::with_capacity(perSampleReadList.len());
        for reads in perSampleReadList {
            let rows = self.computeReadLikelihoodsForSample(alleles, reads)?;
            result.push(SampleEvidenceLikelihoods::new(
                rows,
                reads.len(),
                reference,
            )?);
        }
        self.scoring
            .normalizeAndFilter(&mut result, perSampleReadList)?;
        Ok(result)
    }
}
