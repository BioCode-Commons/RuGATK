//! PD likelihood dispatch with the same quality model as ordinary PairHMM.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    failure::HtsResult,
    logless_pd_pairhmm::Read,
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    pairhmm_likelihood_calculation_engine_native::{self as ordinary, ReadScoreModel},
    pd_pairhmm_native::{Allele, PDPairHMM, ProcessedRead},
    pd_pairhmm_native_argument_collection::PDPairHMMNativeArgumentCollection,
    queryname_sam::{exception, sam_error},
    simple_interval::SimpleInterval,
    vector_logless_pair_pdhmm::VectorLoglessPairPDHMM,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub const UNCLIPPED_ORIGINAL_SPAN_ATTR: &str = "originalAlignment";
pub type QualityModifiedRead = ordinary::QualityModifiedRead<SimpleInterval>;
enum Implementation {
    Logless(PDPairHMM),
    Vector(VectorLoglessPairPDHMM),
}

pub struct PDPairHMMLikelihoodCalculationEngine {
    scoring: ReadScoreModel,
    rangeForReadOverlapToDeterminedBases: i32,
    pdPairHMM: Implementation,
}

impl PDPairHMMLikelihoodCalculationEngine {
    pub fn new(
        constantGCP: i8,
        log10globalReadMismappingRate: f64,
        pcrErrorModel: PCRErrorModel,
        baseQualityScoreThreshold: i8,
        disableCapReadQualitiesToMapQ: bool,
        modifySoftclippedBases: bool,
        rangeForReadOverlapToDeterminedBases: i32,
    ) -> HtsResult<Self> {
        let scoring = ReadScoreModel::new(
            constantGCP,
            log10globalReadMismappingRate,
            pcrErrorModel,
            baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ,
            modifySoftclippedBases,
        )?;
        Ok(Self {
            scoring,
            rangeForReadOverlapToDeterminedBases,
            pdPairHMM: Implementation::Logless(PDPairHMM::default()),
        })
    }
    /// Select the SCALAR/AVX2/AVX512 arithmetic and batch layout used by
    /// VectorLoglessPairPDHMM, without loading GKL.
    pub fn withNativeArguments(
        mut self,
        args: PDPairHMMNativeArgumentCollection,
    ) -> HtsResult<Self> {
        self.pdPairHMM = Implementation::Vector(VectorLoglessPairPDHMM::new(args)?);
        Ok(self)
    }
    pub fn applyPCRErrorModel(
        &self,
        bases: &[u8],
        insertions: &mut [u8],
        deletions: &mut [u8],
    ) -> HtsResult<()> {
        self.scoring
            .applyPCRErrorModel(bases, insertions, deletions)
    }
    pub fn modifyReadQualities(&self, reads: &[SAMRecord]) -> HtsResult<Vec<QualityModifiedRead>> {
        self.scoring.modifyReadQualities(reads, |original| {
            SimpleInterval::new(
                Some(original.getReferenceName()),
                original.getUnclippedStart().map_err(sam_error)?,
                original.getUnclippedEnd().map_err(sam_error)?,
            )
            .map_err(|e| exception(e.class, e.message))
        })
    }
    /// One sample, before normalization and poorly modeled evidence filtering.
    pub fn computeReadLikelihoods(
        &mut self,
        alleles: &[Allele<'_>],
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<Vec<f64>>> {
        let prepared = self.modifyReadQualities(reads)?;
        let gcp = vec![
            self.scoring.constantGCP;
            prepared.iter().map(|r| r.bases.len()).max().unwrap_or(0)
        ];
        let input: Vec<_> = prepared
            .iter()
            .map(|r| ProcessedRead {
                read: Read {
                    bases: &r.bases,
                    quals: &r.quals,
                    insertionGOP: &r.insertionGOP,
                    deletionGOP: &r.deletionGOP,
                    overallGCP: &gcp[..r.bases.len()],
                },
                originalSpan: Some(&r.originalSpan),
            })
            .collect();
        let margin = self.rangeForReadOverlapToDeterminedBases;
        match &mut self.pdPairHMM {
            Implementation::Logless(hmm) => hmm.computeLog10Likelihoods(alleles, &input, margin),
            Implementation::Vector(hmm) => hmm.computeLog10Likelihoods(alleles, &input, margin),
        }
    }
}
impl PDPairHMMLikelihoodCalculationEngine {
    pub fn withReadDisqualification(
        mut self,
        dynamicDisqualification: bool,
        readDisqualificationScale: f64,
        expectedErrorRatePerBase: f64,
        symmetricallyNormalizeAllelesToReference: bool,
    ) -> Self {
        self.scoring.options.dynamicDisqualification = dynamicDisqualification;
        self.scoring.options.readDisqualificationScale = readDisqualificationScale;
        self.scoring.options.expectedErrorRatePerBase = expectedErrorRatePerBase;
        self.scoring
            .options
            .symmetricallyNormalizeAllelesToReference = symmetricallyNormalizeAllelesToReference;
        self
    }

    fn initializePairHMM(
        &mut self,
        alleles: &[Allele<'_>],
        perSampleReadList: &[&[SAMRecord]],
    ) -> HtsResult<()> {
        let maxRead = perSampleReadList
            .iter()
            .flat_map(|sample| sample.iter())
            .map(SAMRecord::getReadLength)
            .max()
            .unwrap_or(0);
        let maxHap = i32::try_from(crate::pd_pairhmm_native::findMaxAlleleLength(alleles))
            .map_err(|_| {
                exception(
                    "java.lang.OutOfMemoryError",
                    "Requested array size exceeds VM limit",
                )
            })?;
        match &mut self.pdPairHMM {
            Implementation::Logless(hmm) => hmm.initialize(maxRead, maxHap),
            Implementation::Vector(hmm) => hmm.initialize(maxRead, maxHap),
        }
    }

    /// The input allele list has already been indexed and deduplicated.
    /// The 4.7.0.0 PD path filters even when filterPoorly is false.
    pub fn computeReadLikelihoodsPartiallyDetermined(
        &mut self,
        alleles: &[Allele<'_>],
        reference: Option<usize>,
        perSampleReadList: &[&[SAMRecord]],
        _filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        self.initializePairHMM(alleles, perSampleReadList)?;
        let mut result = Vec::with_capacity(perSampleReadList.len());
        for reads in perSampleReadList {
            let rows = self.computeReadLikelihoods(alleles, reads)?;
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
