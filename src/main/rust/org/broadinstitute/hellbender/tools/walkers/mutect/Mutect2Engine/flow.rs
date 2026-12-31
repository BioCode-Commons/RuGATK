//! Flow-space read likelihoods for somatic genotyping. Use each sample's
//! original evidence indices when disqualifying and realigning reads.
use super::GenotypingInput;
use crate::{
    allele_likelihoods_native::{switchToNaturalLog, SampleEvidenceLikelihoods},
    assembly_based_caller_argument_collection::AssemblyBasedCallerArgumentCollection,
    failure::HtsResult,
    flow_based_alignment_argument_collection_native::FlowBasedAlignmentArgumentCollection,
    flow_based_alignment_likelihood_engine_native::FlowBasedAlignmentLikelihoodEngine,
    haplotype_region_walker::RegionHaplotype,
    pairhmm_likelihood_calculation_engine::ReadLikelihoodOptions,
    qual_quantizer::log10,
    read_likelihood_calculation_engine_native::calculateLog10DynamicReadQualThreshold,
    trimmed_reads_reader::TrimmedRead,
    variant_walker_base_native::internal,
};

use crate::flow_based_hmm_engine_native::FlowBasedHMMEngine;

pub(crate) enum LikelihoodEngine {
    Pair(
        Box<
            crate::pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
        >,
    ),
    Flow(Box<FlowScorer>),
}

enum FlowEngine {
    Alignment(FlowBasedAlignmentLikelihoodEngine),
    Hmm(FlowBasedHMMEngine),
}

pub(crate) struct FlowScorer {
    engine: FlowEngine,
    options: ReadLikelihoodOptions,
    largeErrorRate: f64,
}
impl FlowScorer {
    pub(crate) fn new(
        mut args: FlowBasedAlignmentArgumentCollection,
        options: ReadLikelihoodOptions,
    ) -> HtsResult<Self> {
        args.reuseReaderMatrix = false;
        let largeErrorRate = args.flow.fillingValue.max(1e-6);
        let engine =
            FlowBasedAlignmentLikelihoodEngine::new(args, options.log10globalReadMismappingRate)?;
        Ok(Self {
            engine: FlowEngine::Alignment(engine),
            options,
            largeErrorRate,
        })
    }
    pub(crate) fn hmm(engine: FlowBasedHMMEngine, options: ReadLikelihoodOptions) -> Self {
        Self {
            engine: FlowEngine::Hmm(engine),
            options,
            largeErrorRate: 0.001,
        }
    }
    // The flow engine uses separate ceilings for ordinary and large errors.
    fn minimum(&self, len: i32, qualities: &[u8]) -> HtsResult<f64> {
        let opt = &self.options;
        let mut ordinary = (f64::from(len) * opt.expectedErrorRatePerBase).ceil();
        let mut large = (f64::from(len) * self.largeErrorRate).ceil();
        // FlowBasedHMM keeps both minimum error counts even when dynamic
        // disqualification is enabled. FlowBased only keeps them in fixed mode.
        if !opt.dynamicDisqualification || matches!(&self.engine, FlowEngine::Hmm(_)) {
            ordinary = ordinary.max(3.0);
            large = large.max(2.0);
        }
        let cutoff =
            ordinary * log10(opt.expectedErrorRatePerBase) + large * log10(self.largeErrorRate);
        if opt.dynamicDisqualification {
            let dynamic =
                calculateLog10DynamicReadQualThreshold(qualities, opt.readDisqualificationScale)?;
            if dynamic < cutoff {
                return Ok(dynamic);
            }
        }
        Ok(cutoff)
    }
    pub(crate) fn compute(
        &mut self,
        g: &mut GenotypingInput<'_>,
        caller: &AssemblyBasedCallerArgumentCollection,
    ) -> HtsResult<Vec<SampleEvidenceLikelihoods>> {
        let haps = g
            .assemblyResult
            .getHaplotypeList()
            .iter()
            .map(|h| {
                Ok(RegionHaplotype {
                    genomeLocation: h
                        .getGenomeLocation()
                        .cloned()
                        .ok_or_else(|| internal("Missing flow haplotype interval"))?,
                    bases: h.getBases().to_vec(),
                    cigar: h
                        .getCigar()
                        .ok_or_else(|| internal("Missing flow haplotype CIGAR"))?
                        .to_vec(),
                })
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let borrowed = haps.iter().collect::<Vec<_>>();
        let mut ll = Vec::with_capacity(g.reads.len());
        for records in &g.reads {
            let reads = records
                .iter()
                .map(|r| TrimmedRead::untrimmed(r.as_ref().clone()))
                .collect::<Vec<_>>();
            let mut sample = match &mut self.engine {
                FlowEngine::Alignment(engine) => {
                    engine.computeReadLikelihoods(&borrowed, g.originalHeader, &reads, &g.span)?
                }
                FlowEngine::Hmm(engine) => {
                    engine.computeReadLikelihoods(&borrowed, g.originalHeader, &reads)?
                }
            };
            sample.filterPoorlyModeledEvidenceForReads(Some(records.as_slice()), |idx| {
                let r = records[idx].as_ref();
                self.minimum(r.getReadLength(), r.getBaseQualities().unwrap_or_default())
            })?;
            ll.push(sample);
        }
        let mut natural = false;
        switchToNaturalLog(&mut ll, &mut natural)?;
        g.realignWithLogScale(&ll, caller, natural)?;
        Ok(ll)
    }
}
