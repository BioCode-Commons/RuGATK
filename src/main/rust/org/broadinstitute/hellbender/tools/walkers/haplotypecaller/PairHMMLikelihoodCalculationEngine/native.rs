//! Ordinary LOGLESS_CACHING and vector PairHMM matrices
//! with the standard or DRAGstr indel score imputator.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    dragstr_pairhmm_input_score_imputator::DragstrPairHMMInputScoreImputator,
    dragstr_params::DragstrParams,
    failure::{Failure, HtsResult},
    logless_pairhmm_native::Read,
    math_utils::fastRound,
    pairhmm_likelihood_calculation_engine::{
        adjustIndelQualities, capQualityArrays, PCRErrorModel, ReadLikelihoodOptions,
        HMM_BASE_QUALITIES_TAG,
    },
    pairhmm_native::{PairHMM, ResultsWriter, ScalarOutput},
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    quality_utils::MIN_USABLE_Q_SCORE,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_likelihood_calculation_engine::MAX_REPEAT_LENGTH,
    read_likelihood_calculation_engine_native::filterPoorlyModeledEvidence,
    read_utils_native::getQualityTagAsString,
    vector_logless_pairhmm_native::{Haplotype, VectorLoglessPairHMM},
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    samtools::{CigarOperator, SAMRecord, SAMUtils},
};
use rupicard_jdk::java::lang::math::exp_f64;
use std::borrow::{Borrow, Cow};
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

struct PreparedRead<'a, S> {
    bases: Cow<'a, [u8]>,
    quals: Arc<Vec<u8>>,
    insertionGOP: Vec<u8>,
    // None means identical BI and BD, including two absent tags.
    deletionGOP: Option<Vec<u8>>,
    originalSpan: S,
}

impl<S> PreparedRead<'_, S> {
    fn deletion(&self) -> &[u8] {
        self.deletionGOP.as_deref().unwrap_or(&self.insertionGOP)
    }

    fn into_owned(self) -> QualityModifiedRead<S> {
        QualityModifiedRead {
            bases: self.bases.into_owned(),
            quals: self.quals,
            deletionGOP: self.deletionGOP.unwrap_or_else(|| self.insertionGOP.clone()),
            insertionGOP: self.insertionGOP,
            originalSpan: self.originalSpan,
        }
    }
}

pub(crate) struct ReadScoreModel {
    pub(crate) constantGCP: u8,
    dragstr: Option<DragstrPairHMMInputScoreImputator>,
    pcrIndelErrorModelCache: Option<[u8; MAX_REPEAT_LENGTH + 1]>,
    baseQualityScoreThreshold: i8,
    disableCapReadQualitiesToMapQ: bool,
    modifySoftclippedBases: bool,
    pub(crate) options: ReadLikelihoodOptions,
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

fn indel_qualities(text: Option<&str>, count: usize) -> HtsResult<Vec<u8>> {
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
        let mut model = Self::beforeHMM(
            constantGCP, log10globalReadMismappingRate, baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ, modifySoftclippedBases,
        )?;
        model.afterHMM(pcrErrorModel)?;
        Ok(model)
    }

    fn beforeHMM(
        constantGCP: i8,
        log10globalReadMismappingRate: f64,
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
        Ok(Self {
            constantGCP: constantGCP as u8,
            dragstr: None,
            pcrIndelErrorModelCache: None,
            baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ,
            modifySoftclippedBases,
            options: ReadLikelihoodOptions {
                log10globalReadMismappingRate,
                ..ReadLikelihoodOptions::default()
            },
        })
    }

    fn afterHMM(&mut self, pcrErrorModel: PCRErrorModel) -> HtsResult<()> {
        if self.dragstr.is_none() {
            self.pcrIndelErrorModelCache = initializePCRErrorModel(pcrErrorModel);
        }
        if self.baseQualityScoreThreshold < MIN_USABLE_Q_SCORE {
            return Err(invalid(format!("baseQualityScoreThreshold must be greater than or equal to {MIN_USABLE_Q_SCORE} (QualityUtils.MIN_USABLE_Q_SCORE)")));
        }
        Ok(())
    }

    pub fn applyPCRErrorModel(
        &self,
        readBases: &[u8],
        readInsQuals: &mut [u8],
        readDelQuals: &mut [u8],
    ) -> HtsResult<()> {
        adjustIndelQualities(
            self.pcrIndelErrorModelCache.as_ref(),
            readBases,
            readInsQuals,
            Some(readDelQuals),
        )
    }

    fn capMinimumReadQualities(
        &self,
        read: &SAMRecord,
        qualities: &mut [u8],
        ins: &mut [u8],
        del: Option<&mut [u8]>,
    ) -> HtsResult<()> {
        let mapq = (!self.disableCapReadQualitiesToMapQ && !qualities.is_empty())
            .then(|| read.getMappingQuality());
        capQualityArrays(mapq, self.baseQualityScoreThreshold, qualities, ins, del)
    }

    pub(crate) fn modifyReadQualities<S>(
        &self,
        reads: &[impl Borrow<SAMRecord>],
        span: impl Fn(&SAMRecord) -> HtsResult<S>,
    ) -> HtsResult<Vec<QualityModifiedRead<S>>> {
        self.prepareReadQualities(reads, span, PreparedRead::into_owned)
    }

    // During a single scoring call unchanged SAM bases are immutable and
    // can be borrowed. Keep a snapshot for a temporary hard-clipped record.
    // The public and PD paths still request fully owned modified reads.
    fn prepareReadQualities<'a, S, R>(
        &self,
        reads: &'a [impl Borrow<SAMRecord>],
        span: impl Fn(&SAMRecord) -> HtsResult<S>,
        retain: impl Fn(PreparedRead<'a, S>) -> R,
    ) -> HtsResult<Vec<R>> {
        let mut result = Vec::with_capacity(reads.len());
        for read in reads {
            let read: &'a SAMRecord = read.borrow();
            let mut clipped;
            let (current, originalBases) = if !self.modifySoftclippedBases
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
                (&clipped, None)
            } else {
                (read, Some(read.getReadBases().unwrap_or_default()))
            };
            let bases = match originalBases {
                Some(bases) => bases,
                None => current.getReadBases().unwrap_or_default(),
            };
            let originalSpan = span(read)?;
            let mut quals = current.getBaseQualities().unwrap_or_default().to_vec();
            // Finish BI decoding before reading BD to preserve error order.
            // Equal tags receive the same PCR limits and minimum qualities.
            let bi = getQualityTagAsString(current, "BI")?;
            let mut insertionGOP = indel_qualities(bi.as_deref(), quals.len())?;
            let bd = getQualityTagAsString(current, "BD")?;
            let mut deletionGOP = if bi == bd {
                None
            } else {
                Some(indel_qualities(bd.as_deref(), quals.len())?)
            };
            adjustIndelQualities(
                self.pcrIndelErrorModelCache.as_ref(),
                bases,
                &mut insertionGOP,
                deletionGOP.as_deref_mut(),
            )?;
            self.capMinimumReadQualities(
                current,
                &mut quals,
                &mut insertionGOP,
                deletionGOP.as_deref_mut(),
            )?;
            let quals = Arc::new(quals);
            read.setTransientAttribute(HMM_BASE_QUALITIES_TAG, Some(quals.clone()));
            let n = bases.len();
            let delLen = deletionGOP.as_ref().map_or(insertionGOP.len(), Vec::len);
            if quals.len() != n || insertionGOP.len() != n || delLen != n {
                return Err(invalid(format!("Read bases and read quality arrays aren't the same size: Bases: {n} vs Base Q's: {} vs Insert Q's: {} vs Delete Q's: {delLen}.",quals.len(),insertionGOP.len())));
            }
            result.push(retain(PreparedRead {
                bases: match originalBases {
                    Some(bases) => Cow::Borrowed(bases),
                    None => Cow::Owned(bases.to_vec()),
                },
                quals,
                insertionGOP,
                deletionGOP,
                originalSpan,
            }));
        }
        Ok(result)
    }
}
impl ReadScoreModel {
    pub(crate) fn normalizeAndFilter(
        &self,
        result: &mut [SampleEvidenceLikelihoods],
        perSampleReadList: &[&[impl Borrow<SAMRecord>]],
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

enum Implementation {
    Log10(crate::log10_pairhmm_native::Log10PairHMM),
    Logless(PairHMM),
    // The vector kernel needs a read-major workspace only for distinct
    // reads. Keep its capacity between samples and assembly regions.
    Vector(VectorLoglessPairHMM, Vec<f64>),
}

pub struct PairHMMLikelihoodCalculationEngine {
    scoring: ReadScoreModel,
    pairHMM: Implementation,
    debugOutputStream: Option<Box<ResultsWriter>>,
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
        Self::newWithResultsFile(
            constantGCP, options, pcrErrorModel, baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ, modifySoftclippedBases, None, Ok,
        )
    }

    /// In the original constructor argument checks precede HMM creation,
    /// but the PCR cache and quality threshold follow opening the file.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn newWithResultsFile(
        constantGCP: i8,
        options: ReadLikelihoodOptions,
        pcrErrorModel: PCRErrorModel,
        baseQualityScoreThreshold: i8,
        disableCapReadQualitiesToMapQ: bool,
        modifySoftclippedBases: bool,
        resultsFile: Option<&HtsPath>,
        makeNewHMM: impl FnOnce(Self) -> HtsResult<Self>,
    ) -> HtsResult<Self> {
        let mut scoring = ReadScoreModel::beforeHMM(
            constantGCP, options.log10globalReadMismappingRate, baseQualityScoreThreshold,
            disableCapReadQualitiesToMapQ, modifySoftclippedBases,
        )?;
        scoring.options = options;
        let mut engine = makeNewHMM(Self {
            scoring,
            pairHMM: Implementation::Logless(PairHMM::default()),
            debugOutputStream: None,
        })?;
        engine.debugOutputStream = resultsFile
            .map(ResultsWriter::setAndInitializeDebugOutputStream)
            .transpose()?;
        engine.scoring.afterHMM(pcrErrorModel)?;
        Ok(engine)
    }

    pub fn close(&mut self) -> HtsResult<()> {
        if let Some(output) = self.debugOutputStream.take() {
            output.close()?;
        }
        Ok(())
    }

    /// As in the GATK constructor, supplying DRAGstr disables the PCR
    /// model. Quality modification still runs before gap imputation.
    pub fn withDragstrParams(mut self, params: DragstrParams) -> Self {
        self.scoring.pcrIndelErrorModelCache = None;
        self.scoring.dragstr = Some(DragstrPairHMMInputScoreImputator::of(params));
        self
    }

    pub fn withLog10PairHMM(mut self, exact: bool) -> Self {
        self.pairHMM = Implementation::Log10(crate::log10_pairhmm_native::Log10PairHMM::new(exact));
        self
    }

    /// Select the original vector arithmetic and precision policy. The
    /// caller distinguishes AVX_LOGLESS_CACHING from its OpenMP variant.
    pub fn withNativeArguments(
        self,
        args: PairHMMNativeArgumentCollection,
        openMP: bool,
    ) -> HtsResult<Self> {
        Ok(self.withVector(VectorLoglessPairHMM::new(args, openMP)?))
    }

    pub(crate) fn withVector(mut self, vector: VectorLoglessPairHMM) -> Self {
        self.pairHMM = Implementation::Vector(vector, Vec::new());
        self
    }

    fn initializePairHMM(
        model: &mut PairHMM,
        alleles: &[&[u8]],
        perSampleReadList: &[&[impl Borrow<SAMRecord>]],
    ) -> HtsResult<()> {
        let readMaxLength = perSampleReadList
            .iter()
            .flat_map(|s| s.iter())
            .map(|record| record.borrow().getReadLength())
            .max()
            .unwrap_or(0);
        let haplotypeMaxLength = i32::try_from(alleles.iter().map(|a| a.len()).max().unwrap_or(0))
            .map_err(|_| {
                exception(
                    "java.lang.OutOfMemoryError",
                    "Requested array size exceeds VM limit",
                )
            })?;
        model.initialize(readMaxLength, haplotypeMaxLength)
    }

    pub fn modifyReadQualities(
        &self,
        reads: &[SAMRecord],
    ) -> HtsResult<Vec<QualityModifiedRead<()>>> {
        // Only the PD engine requests the original unclipped interval.
        self.scoring.modifyReadQualities(reads, |_| Ok(()))
    }

    /// The bases-only overload receives an already indexed allele list.
    /// The index distinguishes equal sequences that were distinct in that
    /// list. Prefer computeReadLikelihoodsWithHaplotypes when metadata exists.
    pub fn computeReadLikelihoods(
        &mut self,
        alleles: &[&[u8]],
        reference: Option<usize>,
        perSampleReadList: &[&[SAMRecord]],
        filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        self.computeReadLikelihoodsForRecords(alleles, reference, perSampleReadList, filterPoorly)
    }

    fn computeReadLikelihoodsForRecords(
        &mut self,
        alleles: &[&[u8]],
        reference: Option<usize>,
        perSampleReadList: &[&[impl Borrow<SAMRecord>]],
        filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        match &mut self.pairHMM {
            Implementation::Log10(model) => {
                self.scoring
                    .computeSamples(reference, perSampleReadList, |input| {
                        model.computeLog10LikelihoodsWithResults(
                            alleles, input, ScalarOutput::MatrixOnly(self.debugOutputStream.as_deref_mut()),
                        )
                    })
            }
            Implementation::Logless(model) => {
                Self::initializePairHMM(model, alleles, perSampleReadList)?;
                self.scoring
                    .computeSamples(reference, perSampleReadList, |input| {
                        model.computeLog10LikelihoodsWithResults(
                            alleles, input, ScalarOutput::MatrixOnly(self.debugOutputStream.as_deref_mut()),
                        )
                    })
            }
            Implementation::Vector(..) => {
                let haplotypes: Vec<_> = alleles
                    .iter()
                    .enumerate()
                    .map(|(i, &bases)| Haplotype {
                        bases,
                        reference: reference == Some(i),
                        uniquenessValue: i as i32,
                    })
                    .collect();
                self.computeReadLikelihoodsWithRecords(
                    &haplotypes,
                    reference,
                    perSampleReadList,
                    filterPoorly,
                )
            }
        }
    }

    /// Input haplotypes are in IndexedAlleleList order. The vector path
    /// builds its index once before visiting samples, independent of the
    /// number of reads and of their post-clipping lengths.
    pub fn computeReadLikelihoodsWithHaplotypes(
        &mut self,
        alleles: &[Haplotype<'_>],
        reference: Option<usize>,
        perSampleReadList: &[&[SAMRecord]],
        filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        self.computeReadLikelihoodsWithRecords(alleles, reference, perSampleReadList, filterPoorly)
    }

    pub(crate) fn computeReadLikelihoodsWithRecords(
        &mut self,
        alleles: &[Haplotype<'_>],
        reference: Option<usize>,
        perSampleReadList: &[&[impl Borrow<SAMRecord>]],
        filterPoorly: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        match &mut self.pairHMM {
            Implementation::Vector(model, workspace) => {
                let initialized = model.initialize(alleles);
                self.scoring
                    .computeSamples(reference, perSampleReadList, |input| {
                        let rows = model.computeLog10LikelihoodRows(
                            &initialized, alleles, input, Some(&mut *workspace),
                        )?;
                        if let Some(output) = self.debugOutputStream.as_deref_mut() {
                            // The vector engine has restored duplicates and
                            // mapped every column back to allele-list order.
                            // Scores are still raw until computeSamples returns.
                            for (r, &read) in input.iter().enumerate() {
                                for (a, allele) in alleles.iter().enumerate() {
                                    output.writeToResultsFileIfApplicable(
                                        read, allele.bases, rows[a][r], a == 0,
                                    )?;
                                }
                            }
                        }
                        Ok(rows)
                    })
            }
            Implementation::Logless(_) | Implementation::Log10(_) => {
                let bases: Vec<_> = alleles.iter().map(|a| a.bases).collect();
                self.computeReadLikelihoodsForRecords(&bases, reference, perSampleReadList, filterPoorly)
            }
        }
    }
}

impl ReadScoreModel {
    fn computeReadLikelihoodsForSample(
        &self,
        reads: &[impl Borrow<SAMRecord>],
        compute: &mut impl FnMut(&[Read<'_>]) -> HtsResult<Vec<Vec<f64>>>,
    ) -> HtsResult<Vec<Vec<f64>>> {
        let prepared = self.prepareReadQualities(reads, |_| Ok(()), std::convert::identity)?;
        if crate::haplotype_caller_genotyping_debugger::HaplotypeCallerGenotypingDebugger::isEnabled(
        ) {
            use crate::{
                haplotype_caller_genotyping_debugger::HaplotypeCallerGenotypingDebugger as Debug,
                read_constants::{NO_MAPPING_QUALITY, UNSET_POSITION},
            };
            for (counter, (source, read)) in reads.iter().zip(&prepared).enumerate() {
                // PairHMM's ReadUtils.emptyRead copy preserves the source
                // name but clears the position, mapping quality and CIGAR.
                let name = source.borrow().getReadName().unwrap_or("null");
                let cigar = SAMRecord::NO_ALIGNMENT_CIGAR;
                let pos = UNSET_POSITION;
                Debug::println(&format!("read {counter}: {name} cigar: {cigar} mapQ: {NO_MAPPING_QUALITY} loc: [{pos}-{pos}] unclippedloc: [{pos}-{pos}]"));
                Debug::println(&format!(
                    "{:?}",
                    read.quals.iter().map(|&q| q as i8).collect::<Vec<_>>()
                ));
            }
        }

        if let Some(imputator) = &self.dragstr {
            let scores = prepared
                .iter()
                .map(|r| imputator.impute(&r.bases))
                .collect::<HtsResult<Vec<_>>>()?;
            let input: Vec<_> = prepared
                .iter()
                .zip(&scores)
                .map(|(r, score)| Read {
                    bases: &r.bases,
                    quals: &r.quals,
                    insertionGOP: &score.gop,
                    deletionGOP: &score.gop,
                    overallGCP: &score.gcp,
                })
                .collect();
            return compute(&input);
        }
        let gcp = vec![self.constantGCP; prepared.iter().map(|r| r.bases.len()).max().unwrap_or(0)];
        let input: Vec<_> = prepared
            .iter()
            .map(|r| Read {
                bases: &r.bases,
                quals: &r.quals,
                insertionGOP: &r.insertionGOP,
                deletionGOP: r.deletion(),
                overallGCP: &gcp[..r.bases.len()],
            })
            .collect();
        compute(&input)
    }

    /// GATK 4.7.0.0 normalizes all samples before filtering evidence and
    /// runs the filter regardless of the filterPoorly argument.
    fn computeSamples(
        &self,
        reference: Option<usize>,
        perSampleReadList: &[&[impl Borrow<SAMRecord>]],
        mut compute: impl FnMut(&[Read<'_>]) -> HtsResult<Vec<Vec<f64>>>,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        let mut result = Vec::with_capacity(perSampleReadList.len());
        for reads in perSampleReadList {
            let rows = self.computeReadLikelihoodsForSample(reads, &mut compute)?;
            result.push(SampleEvidenceLikelihoods::new(
                rows,
                reads.len(),
                reference,
            )?);
        }
        self.normalizeAndFilter(&mut result, perSampleReadList)?;
        Ok(result)
    }
}
