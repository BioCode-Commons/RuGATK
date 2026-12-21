//! HaplotypeCaller flow-space HMM, including the read-specific indel model.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods::SampleEvidenceLikelihoods,
    dragstr_pairhmm_input_score_imputator::DragstrPairHMMInputScoreImputator,
    flow_based_alignment_argument_collection::FlowBasedAlignmentArgumentCollection,
    flow_based_argument_collection::FlowBasedArgumentCollection,
    flow_based_haplotype::FlowBasedHaplotype,
    flow_based_pair_hmm::FlowBasedPairHMM,
    flow_based_read::FlowBasedRead,
    flow_based_read_utils::ReadGroupCache,
    gatk_exception::GATKException,
    haplotype::Haplotype,
    java_stack_trace::{AtJavaSite, Site},
    likelihood_engine_argument_collection::LikelihoodEngineArgumentCollection,
    math_utils::fastRound,
    natural_log_utils::unary,
    non_symmetrical_pairhmm_input_score_imputator::NonSymmetricalPairHMMInputScoreImputator,
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::{PairHMMInputScoreImputator, PairHMMReadAdapter},
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    read_likelihood_calculation_engine::{
        filterFlowEvidence, findTandemRepeatUnits, MAX_REPEAT_LENGTH,
    },
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JObject},
    JNIEnv, JavaVM,
};
use std::collections::HashSet;

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.FlowBasedHMMEngine";
const FILE: &str = "FlowBasedHMMEngine.java";
pub const INITIAL_QSCORE: f64 = 40.0;
pub const MIN_USABLE_Q_SCORE_DEFAULT: i8 = 6;

fn site(line: i32) -> Site {
    Site::new(OWNER, "computeReadLikelihoods", FILE, line)
}

enum InputScoreImputator {
    Flat(NonSymmetricalPairHMMInputScoreImputator),
    Dragstr(DragstrPairHMMInputScoreImputator),
}

pub struct FlowBasedHMMEngine<'vm> {
    readDisqualificationScale: f64,
    dynamicReadDisqualification: bool,
    log10globalReadMismappingRate: f64,
    expectedErrorRatePerBase: f64,
    pcrErrorModel: PCRErrorModel,
    fbargs: FlowBasedArgumentCollection,
    flowPairHMM: FlowBasedPairHMM<'vm>,
    minUsableIndelScoreToUse: i8,
    inputScoreImputator: InputScoreImputator,
    pcrIndelErrorModelCache: Option<[u8; MAX_REPEAT_LENGTH + 1]>,
    readGroups: ReadGroupCache,
    adapter: Option<PairHMMReadAdapter>,
}

impl<'vm> FlowBasedHMMEngine<'vm> {
    pub fn new(
        env: &mut JNIEnv,
        vm: &'vm JavaVM,
        fbargs: &FlowBasedAlignmentArgumentCollection,
        args: &LikelihoodEngineArgumentCollection,
        log10globalReadMismappingRate: f64,
    ) -> HtsResult<Self> {
        // AssemblyBasedCallerUtils evaluates this argument before invoking the
        // constructor. In the flow engine DRAGstr does not disable the PCR model.
        let dragstrParams = if args.dontUseDragstrPairHMMScores {
            None
        } else {
            crate::dragstr_param_utils::parse(env, args.dragstrParams.as_deref())?
        };
        let flowPairHMM = FlowBasedPairHMM::new(vm)?;
        if fbargs.flowOrderCycleLength != 4 {
            return Err(GATKException::new(format!(
                "FlowBasedHMMEngine requires flow order of 4 elements but cycle length is specified as {}",
                fbargs.flowOrderCycleLength
            ))
            .into_failure()
            .at_runtime(&[Site::new(OWNER, "<init>", FILE, 79)]));
        }

        // These policies are immutable. Keep the parsed matrices with the
        // policy instead of cloning them for every sample.
        let inputScoreImputator = match dragstrParams {
            None => {
                InputScoreImputator::Flat(NonSymmetricalPairHMMInputScoreImputator::newInstance(
                    args.gcpHMM as i8,
                    args.flatInsertionPenatly as i8,
                    args.flatDeletionPenalty as i8,
                ))
            }
            Some(params) => {
                InputScoreImputator::Dragstr(DragstrPairHMMInputScoreImputator::of(params))
            }
        };
        let mut engine = Self {
            readDisqualificationScale: args.readDisqualificationThresholdConstant,
            dynamicReadDisqualification: args.enableDynamicReadDisqualification,
            log10globalReadMismappingRate,
            expectedErrorRatePerBase: args.expectedErrorRatePerBase,
            pcrErrorModel: args.pcrErrorModel,
            fbargs: fbargs.base.clone(),
            flowPairHMM,
            minUsableIndelScoreToUse: args.minUsableIndelScoreToUse as i8,
            inputScoreImputator,
            pcrIndelErrorModelCache: None,
            readGroups: ReadGroupCache::default(),
            adapter: None,
        };
        engine
            .initializePCRErrorModel(env)
            .at(env, Site::new(OWNER, "<init>", FILE, 82))?;
        Ok(engine)
    }

    pub fn computeReadLikelihoods(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[&Haplotype],
        hdr: &JObject,
        perSampleReadList: &[Vec<GlobalRef>],
        filterPoorly: bool,
        normalizeLikelihoods: bool,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        // IndexedAlleleList retains the first equal haplotype. Iterate the
        // input, never the set, so that original allele indices stay stable.
        let mut seen = HashSet::with_capacity(haplotypes.len());
        let indexed: Vec<_> = haplotypes
            .iter()
            .copied()
            .filter(move |&h| seen.insert((h.getUniquenessValue(), h.isReference(), h.getBases())))
            .collect();
        let reference = indexed.iter().position(|h| h.isReference());
        let mut result = Vec::with_capacity(perSampleReadList.len());
        let calculate = |env: &mut JNIEnv| -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
            for reads in perSampleReadList {
                let values = self
                    .computeSampleReadLikelihoods(env, &indexed, hdr, reads)
                    .at(env, site(110))?;
                result.push(SampleEvidenceLikelihoods::new(
                    values,
                    reads.len(),
                    reference,
                )?);
            }
            if normalizeLikelihoods {
                // AlleleLikelihoods validates the cap before it loops over samples.
                let cap = self.log10globalReadMismappingRate;
                if cap >= 0.0 || cap.is_nan() {
                    return Err(Failure(3, "java.lang.IllegalArgumentException: the minimum reference likelihood fall must be negative".into())
                        .at_runtime(&[
                            Site::new("org.broadinstitute.hellbender.utils.Utils", "validateArg", "Utils.java", 798),
                            Site::new("org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods",
                                "normalizeLikelihoods", "AlleleLikelihoods.java", 417),
                            site(113),
                        ]));
                }
                for sample in &mut result {
                    sample.normalizeLikelihoods(cap, true).at(env, site(113))?;
                }
            }
            if filterPoorly {
                let threshold = Self::log10MinTrueLikelihood(
                    env,
                    self.expectedErrorRatePerBase,
                    !self.dynamicReadDisqualification,
                )?;
                filterFlowEvidence(
                    env,
                    &mut result,
                    perSampleReadList,
                    self.dynamicReadDisqualification,
                    self.readDisqualificationScale,
                    threshold,
                )
                .at(env, site(116))?;
            }
            Ok(result)
        };
        if normalizeLikelihoods {
            calculate(env).at(env, site(90))
        } else {
            calculate(env)
        }
    }

    // Flow errors have two separate budgets. Unlike the ordinary model this
    // method deliberately ignores the cap flag, including in dynamic mode.
    pub fn log10MinTrueLikelihood(
        env: &mut JNIEnv,
        expectedErrorRate: f64,
        _capLikelihoods: bool,
    ) -> HtsResult<impl FnMut(&mut JNIEnv, i32) -> HtsResult<f64>> {
        let log10ErrorRate = unary(env, "log10", expectedErrorRate)?;
        let largeEventErrorRate = 0.001;
        let log10catastrophicErrorRate = unary(env, "log10", largeEventErrorRate)?;
        Ok(move |env: &mut JNIEnv, length: i32| {
            let mut budget = |floor: f64, rate: f64| -> HtsResult<f64> {
                let errors = unary(env, "ceil", f64::from(length) * rate)?;
                Ok(env
                    .call_static_method(
                        "java/lang/Math",
                        "max",
                        "(DD)D",
                        &[floor.into(), errors.into()],
                    )?
                    .d()?)
            };
            let maxErrorsForRead = budget(3.0, expectedErrorRate)?;
            let maxCatastrophicErrorsForRead = budget(2.0, largeEventErrorRate)?;
            Ok(maxErrorsForRead * log10ErrorRate
                + maxCatastrophicErrorsForRead * log10catastrophicErrorRate)
        })
    }

    fn initializePCRErrorModel(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if !self.pcrErrorModel.hasRateFactor() {
            return Ok(());
        }
        let mut cache = [0; MAX_REPEAT_LENGTH + 1];
        let factor = self.pcrErrorModel.getRateFactor();
        for (n, q) in cache.iter_mut().enumerate() {
            *q = Self::getErrorModelAdjustedQual(env, n, factor, self.minUsableIndelScoreToUse)?;
        }
        self.pcrIndelErrorModelCache = Some(cache);
        Ok(())
    }

    pub fn applyPCRErrorModel(
        &self,
        readBases: &[u8],
        readInsQuals: &mut [u8],
        readDelQuals: &mut [u8],
    ) -> HtsResult<()> {
        let Some(cache) = &self.pcrIndelErrorModelCache else {
            return Ok(());
        };
        for i in 1..readBases.len() {
            let index = i - 1;
            let limit = cache[findTandemRepeatUnits(readBases, index).1];
            for (scores, line) in [(&mut *readInsQuals, 177), (&mut *readDelQuals, 178)] {
                let len = scores.len();
                let q = scores
                    .get_mut(index)
                    .ok_or_else(|| outOfBounds(index, len, "applyPCRErrorModel", line))?;
                *q = (*q).min(limit);
            }
        }
        Ok(())
    }

    fn capMinimumReadIndelQualities(
        readInsQuals: &mut [u8],
        readDelQuals: &mut [u8],
        minUsableQualScore: i8,
    ) -> HtsResult<()> {
        // The PCR comparison is unsigned. This second comparison widens
        // Java bytes with their sign intact, including user-specified values.
        for (i, ins) in readInsQuals.iter_mut().enumerate() {
            *ins = (*ins as i8).max(minUsableQualScore) as u8;
            let len = readDelQuals.len();
            let del = readDelQuals
                .get_mut(i)
                .ok_or_else(|| outOfBounds(i, len, "capMinimumReadIndelQualities", 185))?;
            *del = (*del as i8).max(minUsableQualScore) as u8;
        }
        Ok(())
    }

    pub fn getErrorModelAdjustedQual(
        env: &mut JNIEnv,
        repeatLength: usize,
        rateFactor: f64,
        minUsableIndelScoreToUse: i8,
    ) -> HtsResult<u8> {
        let exponent = repeatLength as f64 / (rateFactor * std::f64::consts::PI);
        let q = fastRound(INITIAL_QSCORE - unary(env, "exp", exponent)? + 1.0);
        Ok(i32::from(minUsableIndelScoreToUse).max(q) as u8)
    }

    fn initializeFlowPairHMM(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[FlowBasedHaplotype],
        reads: &[FlowBasedRead],
    ) -> HtsResult<()> {
        self.initializePCRErrorModel(env)?;
        let readMaxLength = FlowBasedPairHMM::findMaxReadLengthFlow(reads);
        let haplotypeMaxLength = haplotypes
            .iter()
            .map(FlowBasedHaplotype::getKeyLength)
            .max()
            .unwrap_or(0);
        self.flowPairHMM
            .initialize(readMaxLength, haplotypeMaxLength)
            .map_err(|err| {
                if haplotypeMaxLength <= 0 {
                    err.at_runtime(&[
                        Site::new(
                            "org.broadinstitute.hellbender.utils.Utils",
                            "validateArg",
                            "Utils.java",
                            804,
                        ),
                        Site::new(
                            "org.broadinstitute.hellbender.utils.pairhmm.FlowBasedPairHMM",
                            "initialize",
                            "FlowBasedPairHMM.java",
                            245,
                        ),
                    ])
                } else {
                    err
                }
            })
            .at(env, Site::new(OWNER, "initializeFlowPairHMM", FILE, 208))
    }

    /// Private single-sample overload of computeReadLikelihoods.
    fn computeSampleReadLikelihoods(
        &mut self,
        env: &mut JNIEnv,
        haplotypes: &[&Haplotype],
        hdr: &JObject,
        reads: &[GlobalRef],
    ) -> HtsResult<Vec<Vec<f64>>> {
        let mut processedReads = Vec::with_capacity(reads.len());
        let mut processedHaplotypes = Vec::with_capacity(haplotypes.len());
        let (flowOrder, maxClass) =
            self.readGroups
                .sampleFlowOrder(env, hdr, reads, &self.fbargs, site, 224)?;
        for rd in reads {
            let read = env.with_local_frame(32, |env| -> HtsResult<FlowBasedRead> {
                // The GATKRead constructor clears the original record header.
                let mut fbRead =
                    FlowBasedRead::fromRead(env, rd.as_obj(), &flowOrder, maxClass, &self.fbargs)
                        .at(env, site(235))?;
                fbRead.applyAlignment(env).at(env, site(236))?;
                let (bases, mut ins, mut del, gcp) = match &self.inputScoreImputator {
                    InputScoreImputator::Flat(policy) => {
                        if self.adapter.is_none() {
                            self.adapter = Some(PairHMMReadAdapter::new(env)?);
                        }
                        let adapter = self.adapter.as_ref().expect("read adapter initialized");
                        let record = env.new_local_ref(fbRead.asSAMRecord())?;
                        let (ins, del, gcp) = {
                            let mut scores = policy.impute(adapter.read(env, record)?);
                            let ins = scores.insOpenPenalties()?;
                            let del = scores.delOpenPenalties()?;
                            let gcp = scores.gapContinuationPenalties()?;
                            (ins, del, gcp)
                        };
                        (fbRead.getBases(env)?, ins, del, gcp)
                    }
                    InputScoreImputator::Dragstr(policy) => {
                        // Only the two independent open-penalty arrays need
                        // identical initial values. PCR and the cap mutate both.
                        let bases = fbRead.getBases(env)?;
                        let scores = policy.imputeBases(env, &bases).at(env, site(239))?;
                        (bases, scores.gop.clone(), scores.gop, scores.gcp)
                    }
                };
                self.applyPCRErrorModel(&bases, &mut ins, &mut del)
                    .at(env, site(244))?;
                Self::capMinimumReadIndelQualities(
                    &mut ins,
                    &mut del,
                    self.minUsableIndelScoreToUse,
                )
                .at(env, site(245))?;
                fbRead.setReadInsQuals(Some(ins));
                fbRead.setReadDelQuals(Some(del));
                fbRead.setOverallGCP(Some(gcp));
                Ok(fbRead)
            })?;
            processedReads.push(read);
        }
        for h in haplotypes {
            let processed = FlowBasedHaplotype::new(env, h, &flowOrder).at(env, site(257))?;
            processedHaplotypes.push(processed);
        }
        self.initializeFlowPairHMM(env, &processedHaplotypes, &processedReads)
            .at(env, site(261))?;
        self.flowPairHMM
            .computeLog10LikelihoodsFlowBased(env, &processedReads, &processedHaplotypes)
            .at(env, site(264))
    }

    pub fn close(self) {}
}

fn outOfBounds(index: usize, len: usize, method: &'static str, line: i32) -> Failure {
    Failure(
        3,
        format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"
    ),
    )
    .at_runtime(&[Site::new(OWNER, method, FILE, line)])
}
