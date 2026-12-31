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
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_likelihood_calculation_engine::ReadLikelihoodOptions,
    pairhmm_likelihood_calculation_engine::{PCRErrorModel, HMM_BASE_QUALITIES_TAG},
    pairhmm_native::PairHMM,
    pairhmm_native_argument_collection::PairHMMNativeArgumentCollection,
    quality_utils::MIN_USABLE_Q_SCORE,
    queryname_sam::{exception, sam_error},
    read_clipper_native::ReadClipper,
    read_likelihood_calculation_engine::{findTandemRepeatUnits, MAX_REPEAT_LENGTH},
    read_likelihood_calculation_engine_native::filterPoorlyModeledEvidence,
    standard_pairhmm_input_score_imputator::StandardPairHMMInputScoreImputator,
    vector_logless_pairhmm_native::{Haplotype, VectorLoglessPairHMM},
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord};
use rupicard_jdk::java::lang::math::exp_f64;
use std::borrow::Borrow;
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
    dragstr: Option<DragstrPairHMMInputScoreImputator>,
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
            dragstr: None,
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
        reads: &[impl Borrow<SAMRecord>],
        span: impl Fn(&SAMRecord) -> HtsResult<S>,
    ) -> HtsResult<Vec<QualityModifiedRead<S>>> {
        let mut result = Vec::with_capacity(reads.len());
        let policy = StandardPairHMMInputScoreImputator::newInstance(self.constantGCP as i8);
        for read in reads {
            let read = read.borrow();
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
            let imputation = policy.imputeWithQualityCount(current, Some(quals.len()));
            let mut insertionGOP = imputation.insOpenPenalties()?;
            let mut deletionGOP = imputation.delOpenPenalties()?;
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
    Vector(VectorLoglessPairHMM),
}

pub struct PairHMMLikelihoodCalculationEngine {
    scoring: ReadScoreModel,
    pairHMM: Implementation,
    results: Option<Results>,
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
            pairHMM: Implementation::Logless(PairHMM::default()),
            results: None,
        })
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
        mut self,
        args: PairHMMNativeArgumentCollection,
        openMP: bool,
    ) -> HtsResult<Self> {
        self.pairHMM = Implementation::Vector(VectorLoglessPairHMM::new(args, openMP)?);
        Ok(self)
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
                        let rows = model.computeLog10Likelihoods(alleles, input)?;
                        recordResults(&mut self.results, input, |j| alleles[j], &rows)?;
                        Ok(rows)
                    })
            }
            Implementation::Logless(model) => {
                Self::initializePairHMM(model, alleles, perSampleReadList)?;
                self.scoring
                    .computeSamples(reference, perSampleReadList, |input| {
                        let rows = model.computeLog10Likelihoods(alleles, input)?;
                        recordResults(&mut self.results, input, |j| alleles[j], &rows)?;
                        Ok(rows)
                    })
            }
            Implementation::Vector(_) => {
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
            Implementation::Vector(model) => {
                let initialized = model.initialize(alleles);
                self.scoring
                    .computeSamples(reference, perSampleReadList, |input| {
                        let rows = model.computeLog10Likelihoods(&initialized, alleles, input)?;
                        recordResults(&mut self.results, input, |j| alleles[j].bases, &rows)?;
                        Ok(rows)
                    })
            }
            Implementation::Logless(_) | Implementation::Log10(_) => {
                let bases: Vec<_> = alleles.iter().map(|a| a.bases).collect();
                self.computeReadLikelihoodsForRecords(
                    &bases,
                    reference,
                    perSampleReadList,
                    filterPoorly,
                )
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
        let prepared = self.modifyReadQualities(reads, |_| Ok(()))?;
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
                deletionGOP: &r.deletionGOP,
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

use rupicard_jdk::java::util::formatter::DoubleFormat;
use std::io::{BufWriter, Write};
type Results = BufWriter<Box<dyn Write + Send>>;
fn resultsError(e: std::io::Error) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        format!("Error writing to specified HMM results output stream: {e}"),
    )
}
impl PairHMMLikelihoodCalculationEngine {
    pub(crate) fn startResults(&mut self, stream: Box<dyn Write + Send>) -> HtsResult<()> {
        let mut out = BufWriter::new(stream);
        out.write_all(
            b"# hap-bases read-bases read-qual read-ins-qual read-del-qual gcp expected-result",
        )
        .map_err(resultsError)?;
        self.results = Some(out);
        Ok(())
    }
    pub(crate) fn closeResults(&mut self) -> HtsResult<()> {
        if let Some(mut out) = self.results.take() {
            out.flush().map_err(resultsError)?;
        }
        Ok(())
    }
}

/// Both kernels report read-major, unnormalized scores with the exact
/// quality vectors passed to the implementation, including imputed gaps.
fn recordResults<'a>(
    out: &mut Option<Results>,
    input: &[Read<'_>],
    hap: impl Fn(usize) -> &'a [u8],
    rows: &[Vec<f64>],
) -> HtsResult<()> {
    let Some(w) = out else { return Ok(()) };
    static FORMAT: std::sync::LazyLock<DoubleFormat<'static>> =
        std::sync::LazyLock::new(|| DoubleFormat::parse("%e").expect("fixed HMM format"));
    let fq = |q: &[u8]| {
        ruhtsjdk::htsjdk::samtools::SAMUtils::phredToFastq(q)
            .map_err(|e| exception(e.className(), e))
            .map(Option::unwrap_or_default)
    };
    for (i, read) in input.iter().enumerate() {
        let text = format!(
            "{} {} {} {} {}",
            String::from_utf8_lossy(read.bases),
            fq(read.quals)?,
            fq(read.insertionGOP)?,
            fq(read.deletionGOP)?,
            fq(read.overallGCP)?
        );
        for (j, row) in rows.iter().enumerate() {
            let score = FORMAT
                .format(row[i])
                .map_err(|e| exception(e.class, e.message))?;
            write!(w, "\n{} {text} {score}", String::from_utf8_lossy(hap(j)))
                .map_err(resultsError)?;
        }
    }
    Ok(())
}
