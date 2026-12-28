//! Standard non-DRAGstr PairHMM scoring for indexed haplotypes.
//! Raw scores, normalized matrices and retained evidence are exposed separately.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    math_utils::fastRound,
    pairhmm_input_score_imputator::PairHMMReadAdapter,
    read_utils,
    reference_types::Failure,
    sam_record_read::ReadData,
};
use crate::{
    failure::HtsResult,
    quality_utils::MIN_USABLE_Q_SCORE,
    read_likelihood_calculation_engine::{findTandemRepeatUnits, MAX_REPEAT_LENGTH},
};
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{GlobalRef, JObject, JValue},
    JNIEnv,
};

#[cfg(feature = "htsjdk-jni")]
const INITIAL_QSCORE: f64 = 40.0;
#[cfg(feature = "htsjdk-jni")]
const MIN_ADJUSTED_QSCORE: i32 = 10;
pub const HMM_BASE_QUALITIES_TAG: &str = "HMMQuals";

#[derive(Clone, Copy)]
pub enum PCRErrorModel {
    NONE,
    HOSTILE,
    AGGRESSIVE,
    CONSERVATIVE,
}
impl PCRErrorModel {
    pub fn getRateFactor(self) -> f64 {
        match self {
            Self::NONE => 0.0,
            Self::HOSTILE => 1.0,
            Self::AGGRESSIVE => 2.0,
            Self::CONSERVATIVE => 3.0,
        }
    }
    pub fn hasRateFactor(self) -> bool {
        self.getRateFactor() != 0.0
    }
}

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
enum InputScoreImputator {
    Standard(crate::standard_pairhmm_input_score_imputator::StandardPairHMMInputScoreImputator),
    Dragstr(crate::dragstr_pairhmm_input_score_imputator::DragstrPairHMMInputScoreImputator),
}

#[cfg(feature = "htsjdk-jni")]
struct ModifiedQualities {
    bases: Vec<u8>,
    #[cfg(feature = "jdk-math")]
    qualities: Vec<u8>,
    ins: Vec<u8>,
    del: Option<Vec<u8>>,
    #[cfg(feature = "jdk-math")]
    direct: Option<u8>,
}

#[cfg(feature = "htsjdk-jni")]
impl ModifiedQualities {
    fn deletion(&self) -> &[u8] {
        self.del.as_deref().unwrap_or(&self.ins)
    }
}

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub(crate) enum VectorRead {
    Record(GlobalRef),
    Arrays {
        bases: Vec<u8>,
        adjusted: GlobalRef,
        ins: Vec<u8>,
        del: Option<Vec<u8>>,
        constantGCP: u8,
    },
}

#[cfg(feature = "htsjdk-jni")]
pub struct PairHMMLikelihoodCalculationEngine {
    adapter: PairHMMReadAdapter,
    qualityTag: std::cell::OnceCell<GlobalRef>,
    pcrIndelErrorModelCache: Option<[u8; MAX_REPEAT_LENGTH + 1]>,
    baseQualityScoreThreshold: i8,
    disableCapReadQualitiesToMapQ: bool,
    modifySoftclippedBases: bool,
    #[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
    inputScoreImputator: InputScoreImputator,
    #[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
    debug: Option<crate::pairhmm_factory::ResultsWriter>,
}
#[cfg(feature = "htsjdk-jni")]
fn invalid(message: impl std::fmt::Display) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}
fn quality_at(scores: &mut [u8], index: usize) -> HtsResult<&mut u8> {
    let length = scores.len();
    scores.get_mut(index).ok_or_else(|| {
        let message = format!("Index {index} out of bounds for length {length}");
        #[cfg(feature = "htsjdk-jni")]
        {
            Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: {message}"))
        }
        #[cfg(not(feature = "htsjdk-jni"))]
        {
            crate::queryname_sam::exception("java.lang.ArrayIndexOutOfBoundsException", message)
        }
    })
}
fn setToFixedValueIfTooLow(value: u8, min: i8) -> u8 {
    if (value as i8) < min {
        MIN_USABLE_Q_SCORE as u8
    } else {
        value
    }
}

// The original Java and pure Rust readers consume the same quality bytes.
// If BI and BD coincide, their PCR limits and threshold changes coincide too.
pub(crate) fn adjustIndelQualities(
    cache: Option<&[u8; MAX_REPEAT_LENGTH + 1]>,
    bases: &[u8],
    ins: &mut [u8],
    mut del: Option<&mut [u8]>,
) -> HtsResult<()> {
    if let Some(cache) = cache {
        for i in 1..bases.len() {
            let limit = cache[findTandemRepeatUnits(bases, i - 1).1];
            let q = quality_at(ins, i - 1)?;
            *q = (*q).min(limit);
            if let Some(del) = del.as_deref_mut() {
                let q = quality_at(del, i - 1)?;
                *q = (*q).min(limit);
            }
        }
    }
    Ok(())
}

pub(crate) fn capQualityArrays(
    mapq: Option<i32>,
    threshold: i8,
    qualities: &mut [u8],
    ins: &mut [u8],
    mut del: Option<&mut [u8]>,
) -> HtsResult<()> {
    for (i, base) in qualities.iter_mut().enumerate() {
        if let Some(cap) = mapq {
            *base = i32::from(*base).min(cap) as u8;
        }
        *base = setToFixedValueIfTooLow(*base, threshold);
        let q = quality_at(ins, i)?;
        *q = setToFixedValueIfTooLow(*q, MIN_USABLE_Q_SCORE);
        if let Some(del) = del.as_deref_mut() {
            let q = quality_at(del, i)?;
            *q = setToFixedValueIfTooLow(*q, MIN_USABLE_Q_SCORE);
        }
    }
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
impl PairHMMLikelihoodCalculationEngine {
    pub fn new(
        env: &mut JNIEnv,
        constantGCP: i8,
        pcrErrorModel: PCRErrorModel,
        baseQualityScoreThreshold: i8,
        disableCapReadQualitiesToMapQ: bool,
    ) -> HtsResult<Self> {
        if constantGCP < 0 {
            return Err(invalid("gap continuation penalty must be non-negative"));
        }
        let pcrIndelErrorModelCache = Self::initializePCRErrorModel(env, pcrErrorModel)?;
        if baseQualityScoreThreshold < MIN_USABLE_Q_SCORE {
            return Err(invalid(format!("baseQualityScoreThreshold must be greater than or equal to {MIN_USABLE_Q_SCORE} (QualityUtils.MIN_USABLE_Q_SCORE)")));
        }
        Ok(Self{
            adapter:PairHMMReadAdapter::new(env)?,
            qualityTag: std::cell::OnceCell::new(),
            modifySoftclippedBases:true,
            pcrIndelErrorModelCache,baseQualityScoreThreshold,disableCapReadQualitiesToMapQ,
            #[cfg(feature="jdk-math")]
            debug: None,
            #[cfg(feature="jdk-math")]
            inputScoreImputator: InputScoreImputator::Standard(crate::standard_pairhmm_input_score_imputator::StandardPairHMMInputScoreImputator::newInstance(constantGCP)),
        })
    }

    /// The upstream short constructor retains soft-clipped bases. The full
    /// constructor can request hard clipping before PCR adjustment.
    pub fn withModifySoftclippedBases(mut self, enabled: bool) -> Self {
        self.modifySoftclippedBases = enabled;
        self
    }

    fn initializePCRErrorModel(
        env: &mut JNIEnv,
        model: PCRErrorModel,
    ) -> HtsResult<Option<[u8; MAX_REPEAT_LENGTH + 1]>> {
        if !model.hasRateFactor() {
            return Ok(None);
        }
        let mut cache = [0; MAX_REPEAT_LENGTH + 1];
        for (r, q) in cache.iter_mut().enumerate() {
            *q = Self::getErrorModelAdjustedQual(env, r, model.getRateFactor())?;
        }
        Ok(Some(cache))
    }

    fn getErrorModelAdjustedQual(
        env: &mut JNIEnv,
        repeatLength: usize,
        rateFactor: f64,
    ) -> HtsResult<u8> {
        let x = repeatLength as f64 / (rateFactor * std::f64::consts::PI);
        let exp = env
            .call_static_method("java/lang/Math", "exp", "(D)D", &[JValue::Double(x)])?
            .d()?;
        Ok(MIN_ADJUSTED_QSCORE.max(fastRound(INITIAL_QSCORE - exp + 1.0)) as u8)
    }

    pub fn applyPCRErrorModel(
        &self,
        bases: &[u8],
        ins: &mut [u8],
        del: &mut [u8],
    ) -> HtsResult<()> {
        adjustIndelQualities(self.pcrIndelErrorModelCache.as_ref(), bases, ins, Some(del))
    }

    fn capMinimumReadQualities(
        &self,
        read: &mut ReadData,
        qualities: &mut [u8],
        ins: &mut [u8],
        del: Option<&mut [u8]>,
    ) -> HtsResult<()> {
        // A single SAMRecord has one MAPQ and no writes during the loop.
        let mapq = if self.disableCapReadQualitiesToMapQ || qualities.is_empty() {
            None
        } else {
            Some(read.getMappingQuality()?)
        };
        capQualityArrays(
            mapq.map(i32::from),
            self.baseQualityScoreThreshold,
            qualities,
            ins,
            del,
        )
    }

    fn createQualityModifiedRead(
        &self,
        read: &mut ReadData,
        bases: &[u8],
        qualities: &jni::objects::JByteArray,
        ins: &[u8],
        del: &[u8],
    ) -> HtsResult<GlobalRef> {
        let n = read.env.get_array_length(qualities)? as usize;
        if [n, ins.len(), del.len()].iter().any(|&v| v != bases.len()) {
            return Err(invalid(format!("Read bases and read quality arrays aren't the same size: Bases: {} vs Base Q's: {n} vs Insert Q's: {} vs Delete Q's: {}.",bases.len(),ins.len(),del.len())));
        }
        let copy = read_utils::emptyRead(read)?;
        let mut result = self.adapter.read(read.env, copy)?.0;
        let array = result.env.byte_array_from_slice(bases)?;
        result.env.call_method(
            &result.obj,
            "setReadBases",
            "([B)V",
            &[JValue::Object(&array)],
        )?;
        result.setBaseQualities(qualities)?;
        read_utils::setInsertionBaseQualities(&mut result, ins)?;
        read_utils::setDeletionBaseQualities(&mut result, del)?;
        Ok(result.env.new_global_ref(&result.obj)?)
    }

    /// The input records retain their original bases and qualities. Store the
    /// same adjusted quality array on the input and on the processed copy.
    pub fn modifyReadQualities(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
    ) -> HtsResult<Vec<GlobalRef>> {
        self.prepareReads(env, reads, None, |read, adjusted, q| {
            self.createQualityModifiedRead(read, &q.bases, adjusted, &q.ins, q.deletion())
        })
    }

    #[cfg(feature = "jdk-math")]
    fn prepareVectorReads(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
    ) -> HtsResult<Vec<VectorRead>> {
        let standard = match &self.inputScoreImputator {
            InputScoreImputator::Standard(policy) => Some(policy.constantGapContinuationPenalty()),
            InputScoreImputator::Dragstr(_) => None,
        };
        self.prepareReads(env, reads, standard, |read, adjusted, q| {
            if let Some(constantGCP) = q.direct {
                let len = q.bases.len();
                // Only elide the private SAM copy for known concrete
                // records and lossless Phred -> FASTQ -> Phred values.
                if len == q.qualities.len()
                    && len == q.ins.len()
                    && len == q.deletion().len()
                    && q.qualities.iter().all(|&b| b <= i8::MAX as u8)
                    && q.ins.iter().all(|&b| b <= 93)
                    && q.del.as_ref().is_none_or(|d| d.iter().all(|&b| b <= 93))
                {
                    read.read_group_value()?;
                    return Ok(VectorRead::Arrays {
                        bases: q.bases,
                        adjusted: read.env.new_global_ref(adjusted)?,
                        ins: q.ins,
                        del: q.del,
                        constantGCP,
                    });
                }
            }
            self.createQualityModifiedRead(read, &q.bases, adjusted, &q.ins, q.deletion())
                .map(VectorRead::Record)
        })
    }

    // Store the adjusted qualities on the original read before validating
    // the copy, even when the input was temporarily hard-clipped.
    fn prepareReads<T>(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        standard: Option<u8>,
        mut retain: impl FnMut(
            &mut ReadData<'_, '_>,
            &jni::objects::JByteArray<'_>,
            ModifiedQualities,
        ) -> HtsResult<T>,
    ) -> HtsResult<Vec<T>> {
        reads
            .iter()
            .map(|record| {
                env.with_local_frame(128, |env| {
                    let local = env.new_local_ref(record)?;
                    let local = if self.modifySoftclippedBases {
                        local
                    } else {
                        crate::read_clipper::hardClipPairHMMRead(&self.adapter, env, local)?
                    };
                    let mut read = self.adapter.read(env, local)?.0;
                    let bases = read.getBasesNoCopy()?;
                    let mut quals = read.getBaseQualitiesNoCopy()?;
                    let direct = if standard.is_some()
                        && self.adapter.is_concrete_record(&mut read)?
                    {
                        standard
                    } else {
                        None
                    };
                    let (mut ins, mut del) = if direct.is_some() {
                        // For SAMRecord/BAMRecord getBaseQualityCount is the
                        // length of the original qualities just fetched. If
                        // both tags are missing the same Q45 vector suffices.
                        let default = || vec![read_utils::DEFAULT_INSERTION_DELETION_QUAL; quals.len()];
                        let bi = read_utils::getExistingBaseInsertionQualities(&mut read)?;
                        let absent = bi.is_none();
                        let ins = bi.unwrap_or_else(default);
                        let del = match read_utils::getExistingBaseDeletionQualities(&mut read)? {
                            None if absent => None,
                            other => Some(other.unwrap_or_else(default)),
                        };
                        (ins, del)
                    } else {
                        (
                            read_utils::getBaseInsertionQualities(&mut read)?,
                            Some(read_utils::getBaseDeletionQualities(&mut read)?),
                        )
                    };
                    adjustIndelQualities(
                        self.pcrIndelErrorModelCache.as_ref(),
                        &bases,
                        &mut ins,
                        del.as_deref_mut(),
                    )?;
                    self.capMinimumReadQualities(
                        &mut read,
                        &mut quals,
                        &mut ins,
                        del.as_deref_mut(),
                    )?;
                    let adjusted = read.env.byte_array_from_slice(&quals)?;
                    if self.qualityTag.get().is_none() {
                        let name = read.env.new_string(HMM_BASE_QUALITIES_TAG)?;
                        let _ = self.qualityTag.set(read.env.new_global_ref(&name)?);
                    }
                    let key = self.qualityTag.get().expect("HMMQuals key");
                    crate::instance_method::invoke!(
                        read.env,
                        record,
                        "setTransientAttribute",
                        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                        &[JValue::Object(key.as_obj()), JValue::Object(&adjusted)],
                    )?;
                    retain(&mut read, &adjusted, ModifiedQualities {
                        bases,
                        #[cfg(feature = "jdk-math")]
                        qualities: quals,
                        ins,
                        del,
                        #[cfg(feature = "jdk-math")]
                        direct,
                    })
                })
            })
            .collect()
    }

    /// One sample, with the original allele-major likelihood matrix layout.
    #[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
    pub fn computeReadLikelihoods(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        haplotypes: &[&[u8]],
        mode: crate::pairhmm::Log10Mode,
        math: &crate::pairhmm::Log10Math,
    ) -> HtsResult<Vec<Vec<f64>>> {
        self.computeScalar(env, reads, haplotypes, |hap, bases, q| {
            crate::pairhmm::log10_likelihood_with_math(hap, bases, q, mode, true, math)
                .map_err(invalid)
        })
    }
    #[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
    fn computeScalar(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        haplotypes: &[&[u8]],
        mut compute: impl FnMut(&[u8], &[u8], crate::pairhmm::Qualities<'_>) -> HtsResult<f64>,
    ) -> HtsResult<Vec<Vec<f64>>> {
        use crate::{
            pairhmm_input_score_imputation::PairHMMInputScoreImputation,
            pairhmm_input_score_imputator::PairHMMInputScoreImputator,
        };
        let processed = self.modifyReadQualities(env, reads)?;
        let mut matrix = vec![vec![0.; reads.len()]; haplotypes.len()];
        for (i, record) in processed.iter().enumerate() {
            env.with_local_frame(64, |env| -> HtsResult<()> {
                let local = env.new_local_ref(record)?;
                let mut read = self.adapter.read(env, local)?;
                let bases = read.0.getBasesNoCopy()?;
                let base = read.0.getBaseQualitiesNoCopy()?;
                let penalties;
                let scores;
                let q = match &self.inputScoreImputator {
                    InputScoreImputator::Standard(policy) => {
                        penalties = policy.impute(read).penalties()?;
                        penalties.qualities(&base)
                    }
                    InputScoreImputator::Dragstr(policy) => {
                        scores = policy.imputeBases(read.0.env, &bases)?;
                        crate::pairhmm::Qualities {
                            base: &base,
                            insertion: &scores.gop,
                            deletion: &scores.gop,
                            gap_continuation: &scores.gcp,
                        }
                    }
                };
                for (row, hap) in matrix.iter_mut().zip(haplotypes) {
                    row[i] = compute(hap, &bases, q)?;
                    if let Some(writer) = &self.debug {
                        env.with_local_frame(32, |env| {
                            let allele = env.byte_array_from_slice(hap)?;
                            let fields = [&bases[..], q.base, q.insertion, q.deletion, q.gap_continuation]
                                .into_iter().map(|a| env.byte_array_from_slice(a).map(JObject::from))
                                .collect::<jni::errors::Result<Vec<_>>>()?;
                            writer.writeToResultsFileIfApplicable(env, &allele, &fields, row[i])
                        })?;
                    }
                }
                Ok(())
            })?;
        }
        Ok(matrix)
    }
}

pub const DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR: f64 = 1.0;

#[derive(Clone, Copy)]
pub struct ReadLikelihoodOptions {
    pub log10globalReadMismappingRate: f64,
    pub symmetricallyNormalizeAllelesToReference: bool,
    pub dynamicDisqualification: bool,
    pub expectedErrorRatePerBase: f64,
    pub readDisqualificationScale: f64,
}
impl Default for ReadLikelihoodOptions {
    fn default() -> Self {
        Self {
            log10globalReadMismappingRate: -4.5,
            symmetricallyNormalizeAllelesToReference: true,
            dynamicDisqualification: false,
            expectedErrorRatePerBase:
                crate::read_likelihood_calculation_engine::DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            readDisqualificationScale: DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR,
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
impl ReadLikelihoodOptions {
    pub fn normalizeAndFilter(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        result: &mut crate::allele_likelihoods::SampleEvidenceLikelihoods,
    ) -> HtsResult<()> {
        result.normalizeLikelihoods(
            self.log10globalReadMismappingRate,
            self.symmetricallyNormalizeAllelesToReference,
        )?;
        self.filter(env, reads, result)
    }

    fn filter(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        result: &mut crate::allele_likelihoods::SampleEvidenceLikelihoods,
    ) -> HtsResult<()> {
        crate::read_likelihood_calculation_engine::filterPoorlyModeledEvidence(
            env,
            result,
            reads,
            self.dynamicDisqualification,
            self.expectedErrorRatePerBase,
            self.readDisqualificationScale,
        )
    }
}

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
impl PairHMMLikelihoodCalculationEngine {
    /// Run the standard postprocessing on a single sample with indexed, distinct
    /// haplotypes in matrix order. The original public overload always filters.
    pub fn computeSampleLikelihoods(
        &self,
        env: &mut JNIEnv,
        reads: &[JObject],
        haplotypes: &[(&[u8], bool)],
        mode: crate::pairhmm::Log10Mode,
        math: &crate::pairhmm::Log10Math,
        options: ReadLikelihoodOptions,
    ) -> HtsResult<crate::allele_likelihoods::SampleEvidenceLikelihoods> {
        let mut results =
            self.computeReadLikelihoodsBySample(env, &[reads], haplotypes, mode, math, options)?;
        Ok(results.remove(0))
    }

    /// The outer slice is in SampleList order, with one entry per sample,
    /// including samples without evidence. Read indices are sample-local.
    /// Finish scoring every sample before normalizing and then filtering.
    pub fn computeReadLikelihoodsBySample(
        &self,
        env: &mut JNIEnv,
        perSampleReadList: &[&[JObject]],
        haplotypes: &[(&[u8], bool)],
        mode: crate::pairhmm::Log10Mode,
        math: &crate::pairhmm::Log10Math,
        options: ReadLikelihoodOptions,
    ) -> HtsResult<Vec<crate::allele_likelihoods::SampleEvidenceLikelihoods>> {
        let sequences: Vec<_> = haplotypes.iter().map(|h| h.0).collect();
        self.scoreBySample(env, perSampleReadList, haplotypes, options, |env, reads| {
            self.computeReadLikelihoods(env, reads, &sequences, mode, math)
        })
    }

    fn scoreBySample(
        &self,
        env: &mut JNIEnv,
        perSampleReadList: &[&[JObject]],
        haplotypes: &[(&[u8], bool)],
        options: ReadLikelihoodOptions,
        mut compute: impl FnMut(&mut JNIEnv, &[JObject]) -> HtsResult<Vec<Vec<f64>>>,
    ) -> HtsResult<Vec<crate::allele_likelihoods::SampleEvidenceLikelihoods>> {
        use crate::allele_likelihoods::SampleEvidenceLikelihoods;
        if options.log10globalReadMismappingRate > 0.0 {
            return Err(invalid("log10globalReadMismappingRate must be negative"));
        }
        let reference = haplotypes.iter().position(|h| h.1);
        let mut results = Vec::with_capacity(perSampleReadList.len());
        for reads in perSampleReadList {
            let raw = compute(env, reads)?;
            results.push(SampleEvidenceLikelihoods::new(raw, reads.len(), reference)?);
        }
        for result in &mut results {
            result.normalizeLikelihoods(
                options.log10globalReadMismappingRate,
                options.symmetricallyNormalizeAllelesToReference,
            )?;
        }
        for (reads, result) in perSampleReadList.iter().zip(&mut results) {
            options.filter(env, reads, result)?;
        }
        Ok(results)
    }
}

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
pub use ordinary::{OrdinaryPairHMM, PairHMMArguments};

#[cfg(all(feature = "jdk-math", feature = "htsjdk-jni"))]
mod ordinary {
    use super::*;
    use crate::{
        allele_likelihoods::SampleEvidenceLikelihoods,
        pairhmm_factory::{Implementation, PairHMM, BASE_QUALITY_SCORE_THRESHOLD},
    };
    use crate::pairhmm_native_argument_collection::PairHMMNativeArgumentCollection;
    use jni::JavaVM;

    /// Standard PairHMM input scoring. DRAGstr, PD, stepwise and flow-based
    /// models and the debug-output stream have separate upstream paths.
    pub struct PairHMMArguments {
        pub pairHMM: Implementation,
        pub maxNumberOfThreads: i32,
        pub useDoublePrecision: bool,
        pub gcpHMM: i32,
        pub pcrErrorModel: PCRErrorModel,
        pub baseQualityScoreThreshold: i8,
        pub disableCapReadQualitiesToMapQ: bool,
        pub options: ReadLikelihoodOptions,
    }
    impl Default for PairHMMArguments {
        fn default() -> Self {
            let native = PairHMMNativeArgumentCollection::default();
            Self {
                pairHMM: Implementation::FASTEST_AVAILABLE,
                maxNumberOfThreads: native.pairHmmNativeThreads,
                useDoublePrecision: native.useDoublePrecision,
                gcpHMM: 10,
                pcrErrorModel: PCRErrorModel::CONSERVATIVE,
                baseQualityScoreThreshold: BASE_QUALITY_SCORE_THRESHOLD,
                disableCapReadQualitiesToMapQ: false,
                options: ReadLikelihoodOptions::default(),
            }
        }
    }
    pub struct OrdinaryPairHMM<'vm> {
        engine: PairHMMLikelihoodCalculationEngine,
        pairHMM: PairHMM<'vm>,
        options: ReadLikelihoodOptions,
    }
    impl<'vm> OrdinaryPairHMM<'vm> {
        pub fn new(
            env: &mut JNIEnv,
            vm: &'vm JavaVM,
            args: &PairHMMArguments,
            softClipLowQualityEnds: bool,
        ) -> HtsResult<Self> {
            Self::newWithDragstr(env, vm, args, softClipLowQualityEnds, None)
        }

        /// Pass None when DRAGstr scores are disabled or no model is configured.
        pub fn newWithDragstr(
            env: &mut JNIEnv,
            vm: &'vm JavaVM,
            args: &PairHMMArguments,
            softClipLowQualityEnds: bool,
            params: Option<crate::dragstr_params::DragstrParams>,
        ) -> HtsResult<Self> {
            Self::fromArguments(env, vm, args, !softClipLowQualityEnds, params, None)
        }

        pub(crate) fn fromArguments(
            env: &mut JNIEnv,
            vm: &'vm JavaVM,
            args: &PairHMMArguments,
            handleSoftClips: bool,
            params: Option<crate::dragstr_params::DragstrParams>,
            resultsFile: Option<&str>,
        ) -> HtsResult<Self> {
            let native = PairHMMNativeArgumentCollection {
                pairHmmNativeThreads: args.maxNumberOfThreads,
                useDoublePrecision: args.useDoublePrecision,
            }.getPairHMMArgs(env)?;
            let native = env.auto_local(native);
            let gap = args.gcpHMM as i8;
            if gap < 0 {
                return Err(invalid("gap continuation penalty must be non-negative"));
            }
            if args.options.log10globalReadMismappingRate > 0.0 {
                return Err(invalid("log10globalReadMismappingRate must be negative"));
            }
            let pairHMM = args.pairHMM.makeNewHMMWithArgs(env, vm, &native)?;
            let debug = resultsFile
                .map(|path| crate::pairhmm_factory::ResultsWriter::setAndInitializeDebugOutputStream(env, path))
                .transpose()?;
            let mut engine = PairHMMLikelihoodCalculationEngine::new(
                env,
                gap,
                if params.is_some() {
                    PCRErrorModel::NONE
                } else {
                    args.pcrErrorModel
                },
                args.baseQualityScoreThreshold,
                args.disableCapReadQualitiesToMapQ,
            )?
            .withModifySoftclippedBases(handleSoftClips);
            engine.debug = debug;
            if let Some(params) = params {
                engine.inputScoreImputator = InputScoreImputator::Dragstr(
                    crate::dragstr_pairhmm_input_score_imputator::DragstrPairHMMInputScoreImputator::of(params),
                );
            }
            Ok(Self {
                engine,
                pairHMM,
                options: args.options,
            })
        }
        pub fn implementation(&self) -> Implementation {
            self.pairHMM.implementation()
        }
        pub fn close(self, env: &mut JNIEnv) -> HtsResult<()> {
            self.pairHMM.close(env)?;
            if let Some(writer) = self.engine.debug {
                writer.close(env)?;
            }
            Ok(())
        }
        pub(crate) fn computeReadLikelihoods(
            &self,
            env: &mut JNIEnv,
            perSampleReadList: &[Vec<GlobalRef>],
            haplotypes: &[(&[u8], bool)],
        ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
            let capacity = perSampleReadList.iter().map(Vec::len).sum::<usize>() + 16;
            env.with_local_frame(
                i32::try_from(capacity).map_err(|_| invalid("too many reads"))?,
                |env| {
                    let lists = perSampleReadList
                        .iter()
                        .map(|reads| {
                            reads
                                .iter()
                                .map(|r| env.new_local_ref(r))
                                .collect::<jni::errors::Result<Vec<_>>>()
                        })
                        .collect::<jni::errors::Result<Vec<_>>>()?;
                    let samples = lists.iter().map(Vec::as_slice).collect::<Vec<_>>();
                    match &self.pairHMM {
                        PairHMM::Log10(mode, math) => self.engine.computeReadLikelihoodsBySample(
                            env,
                            &samples,
                            haplotypes,
                            *mode,
                            math,
                            self.options,
                        ),
                        PairHMM::Logless(engine) => {
                            let sequences = haplotypes.iter().map(|h| h.0).collect::<Vec<_>>();
                            let mut compute = engine.scorer();
                            self.engine.scoreBySample(
                                env,
                                &samples,
                                haplotypes,
                                self.options,
                                |env, reads| {
                                    self.engine
                                        .computeScalar(env, reads, &sequences, &mut compute)
                                },
                            )
                        }
                        PairHMM::Vector(v) => {
                            let holders = v.initialize(env, haplotypes)?;
                            self.engine.scoreBySample(
                                env,
                                &samples,
                                haplotypes,
                                self.options,
                                |env, reads| {
                                    let processed = self.engine.prepareVectorReads(env, reads)?;
                                    match &self.engine.inputScoreImputator {
                                        InputScoreImputator::Standard(policy) => v
                                            .computeLog10Likelihoods(
                                                env,
                                                &holders,
                                                &processed,
                                                &self.engine.adapter,
                                                policy,
                                                self.engine.debug.as_ref(),
                                            ),
                                        InputScoreImputator::Dragstr(policy) => v
                                            .computeLog10Likelihoods(
                                                env,
                                                &holders,
                                                &processed,
                                                &self.engine.adapter,
                                                policy,
                                                self.engine.debug.as_ref(),
                                            ),
                                    }
                                },
                            )
                        }
                    }
                },
            )
        }
    }
}
