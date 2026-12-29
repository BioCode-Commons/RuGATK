//! FlowBasedHMMEngine for indexed recall and raw FASTA haplotype likelihoods.
#![allow(non_snake_case)]
use crate::{
    allele_likelihoods_native::SampleEvidenceLikelihoods,
    dragstr_pairhmm_input_score_imputator::DragstrPairHMMInputScoreImputator,
    dragstr_params::DragstrParams,
    failure::HtsResult,
    flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection as Args,
    flow_based_alignment_likelihood_engine_native::FlowBasedAlignmentLikelihoodEngine,
    flow_based_haplotype_native::FlowBasedHaplotype,
    flow_based_pair_hmm_native::FlowBasedPairHMM,
    flow_based_read_native::FlowBasedRead,
    haplotype_native::Haplotype,
    haplotype_region_walker::RegionHaplotype,
    math_utils::fastRound,
    non_symmetrical_pairhmm_input_score_imputator::NonSymmetricalPairHMMInputScoreImputator,
    pairhmm_likelihood_calculation_engine::PCRErrorModel,
    queryname_sam::exception,
    read_likelihood_calculation_engine::{findTandemRepeatUnits, MAX_REPEAT_LENGTH},
    trimmed_reads_reader::TrimmedRead,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use rupicard_jdk::java::lang::math::exp_f64;
use std::collections::HashMap;

pub(crate) struct FlowBasedHMMEngine {
    fbargs: Args,
    log10globalReadMismappingRate: f64,
    minUsableIndelScoreToUse: i8,
    pcrIndelErrorModelCache: Option<[u8; MAX_REPEAT_LENGTH + 1]>,
    constant: NonSymmetricalPairHMMInputScoreImputator,
    dragstr: Option<DragstrPairHMMInputScoreImputator>,
    flowPairHMM: FlowBasedPairHMM,
}

impl FlowBasedHMMEngine {
    pub fn new(
        fbargs: Args,
        constantGCP: i8,
        log10globalReadMismappingRate: f64,
        model: PCRErrorModel,
        params: Option<DragstrParams>,
        minUsableIndelScoreToUse: i8,
        flatDeletionPenalty: i8,
        flatInsertionPenalty: i8,
    ) -> HtsResult<Self> {
        if fbargs.flowOrderCycleLength != 4 {
            return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",
                format!("FlowBasedHMMEngine requires flow order of 4 elements but cycle length is specified as {}",fbargs.flowOrderCycleLength)));
        }
        let constant = NonSymmetricalPairHMMInputScoreImputator::newInstance(
            constantGCP,
            flatInsertionPenalty,
            flatDeletionPenalty,
        );
        let dragstr = params.map(DragstrPairHMMInputScoreImputator::of);
        let pcrIndelErrorModelCache =
            Self::initializePCRErrorModel(model, minUsableIndelScoreToUse);
        Ok(Self {
            fbargs,
            constant,
            dragstr,
            pcrIndelErrorModelCache,
            log10globalReadMismappingRate,
            minUsableIndelScoreToUse,
            flowPairHMM: FlowBasedPairHMM::default(),
        })
    }

    fn getErrorModelAdjustedQual(repeatLength: usize, rateFactor: f64, min: i8) -> u8 {
        let x = repeatLength as f64 / (rateFactor * std::f64::consts::PI);
        i32::from(min).max(fastRound(40.0 - exp_f64(x) + 1.0)) as u8
    }
    fn initializePCRErrorModel(
        model: PCRErrorModel,
        min: i8,
    ) -> Option<[u8; MAX_REPEAT_LENGTH + 1]> {
        model.hasRateFactor().then(|| {
            std::array::from_fn(|i| Self::getErrorModelAdjustedQual(i, model.getRateFactor(), min))
        })
    }
    fn applyPCRErrorModel(&self, bases: &[u8], ins: &mut [u8], del: &mut [u8]) -> HtsResult<()> {
        if let Some(cache) = &self.pcrIndelErrorModelCache {
            for i in 0..bases.len().saturating_sub(1) {
                let limit = cache[findTandemRepeatUnits(bases, i).1];
                if i >= ins.len() || i >= del.len() {
                    return Err(exception(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!(
                            "Index {i} out of bounds for length {}",
                            ins.len().min(del.len())
                        ),
                    ));
                }
                ins[i] = ins[i].min(limit);
                del[i] = del[i].min(limit);
            }
        }
        Ok(())
    }
    fn capMinimumReadIndelQualities(&self, ins: &mut [u8], del: &mut [u8]) {
        for q in ins.iter_mut().chain(del) {
            *q = (*q as i8).max(self.minUsableIndelScoreToUse) as u8;
        }
    }

    pub fn computeReadLikelihoods(
        &mut self,
        haplotypes: &[&RegionHaplotype],
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        let mut result = self.computeMatrix(haplotypes, header, reads, |hap, order| {
            FlowBasedHaplotype::new(hap, order)
        })?;
        result.normalizeLikelihoods(self.log10globalReadMismappingRate, true)?;
        Ok(result)
    }

    /// The raw matrix is written without filtering or normalization.
    pub fn computeReadLikelihoodsForFasta(
        &mut self,
        haplotypes: &[Haplotype],
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        self.computeMatrix(haplotypes, header, reads, |hap, order| {
            FlowBasedHaplotype::fromBases(hap.getBases(), order)
        })
    }

    fn computeMatrix<T>(
        &mut self,
        haplotypes: &[T],
        header: &SAMFileHeader,
        reads: &[TrimmedRead],
        convert: impl Fn(&T, &str) -> HtsResult<FlowBasedHaplotype>,
    ) -> HtsResult<SampleEvidenceLikelihoods> {
        let rg = FlowBasedAlignmentLikelihoodEngine::readGroupInfo(
            &self.fbargs,
            &mut HashMap::new(),
            reads.first(),
            header,
        )?;
        let haps = haplotypes
            .iter()
            .map(|h| convert(h, &rg.flowOrder))
            .collect::<HtsResult<Vec<_>>>()?;
        let mut values = (0..haps.len())
            .map(|_| Vec::with_capacity(reads.len()))
            .collect::<Vec<_>>();
        let mut flow = FlowBasedRead::default();
        for input in reads {
            let read = &input.record;
            let bases = read.getReadBases().unwrap_or_default();
            // The HMM consumes applyAlignment(), without trimToHaplotype's
            // additional spreading of boundary probabilities.
            flow.readFullFlowMatrix(read, &rg, &self.fbargs.flow)?;
            let (mut ins, mut del, gcp) = if let Some(imputator) = &self.dragstr {
                let s = imputator.impute(bases)?;
                (s.gop.clone(), s.gop, s.gcp)
            } else {
                self.constant.impute(read)
            };
            self.applyPCRErrorModel(bases, &mut ins, &mut del)?;
            self.capMinimumReadIndelQualities(&mut ins, &mut del);
            self.flowPairHMM.computeLog10LikelihoodsFlowBased(
                &haps,
                bases,
                &flow,
                rg.flowOrder.as_bytes(),
                (&ins, &del, &gcp),
                &mut values,
            )?;
        }
        SampleEvidenceLikelihoods::new(values, reads.len(), None)
    }
}
