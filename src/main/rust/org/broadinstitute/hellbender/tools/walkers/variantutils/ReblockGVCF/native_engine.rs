//! ReblockGVCF creates one HC genotyper for its single input sample.
//! Keep the upstream deletion history across records and input shards.
#![allow(non_snake_case)]

use super::Options;
use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    gatk_annotation_plugin_native::warning,
    genotype_gvcfs_native::genotypingMath,
    genotyping_engine_native::{GenotypingArguments, GenotypingEngine, HaplotypeCallerSite},
    output_mode::OutputMode,
    reference_confidence_mode::ReferenceConfidenceMode,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub(super) struct ReblockEngine {
    engine: GenotypingEngine,
    calculator: AlleleFrequencyCalculator,
    arguments: GenotypingArguments,
    site: HaplotypeCallerSite<'static>,
}

pub(super) fn createGenotypingEngine(options: &Options) -> HtsResult<ReblockEngine> {
    let args = &options.genotypeArgs;
    let confidence = if options.dropLowQuals {
        args.standardConfidenceForCalling
    } else {
        0.0
    };
    // GenotypingEngine constructs its AF calculator before the HC constructor
    // constructs a HomogeneousPloidyModel. Preserve the order of failures.
    let snp = args.snpHeterozygosity.ok_or_else(|| {
        Failure(3, "java.lang.NullPointerException: Cannot invoke \"java.lang.Double.doubleValue()\" because \"genotypeArgs.snpHeterozygosity\" is null".into())
    })?;
    if args.samplePloidy <= 0 {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: does not support negative ploidy".into(),
        ));
    }
    Ok(ReblockEngine {
        engine: GenotypingEngine::new(OutputMode::EMIT_ALL_CONFIDENT_SITES, confidence, true),
        calculator: AlleleFrequencyCalculator::makeCalculator(
            snp,
            args.heterozygosityStandardDeviation,
            args.indelHeterozygosity,
            args.samplePloidy,
            genotypingMath(),
        ),
        arguments: GenotypingArguments {
            maxAlternateAlleles: args.maxAlternateAlleles,
            doAlleleSpecificCalcs: false,
            annotateDiscovered: args.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED,
        },
        // GenotypingEngine.calculateGenotypes(vc) supplies no priors or
        // given events. GVCF mode keeps alternate alleles after AF reduction.
        site: HaplotypeCallerSite {
            givenAlleles: &[],
            referenceConfidenceMode: ReferenceConfidenceMode::GVCF,
            genotypeAssignmentMethod: args.genotypeAssignmentMethod,
            genotypePriors: None,
            usePosteriorProbabilitiesToCalculateQual: args.usePosteriorProbabilitiesToCalculateQual,
        },
    })
}

impl ReblockEngine {
    pub(super) fn calculateGenotypes(
        &mut self,
        vc: &VariantContext,
    ) -> HtsResult<Option<VariantContext>> {
        self.engine.calculateGenotypesForHaplotypeCaller(
            vc,
            &self.calculator,
            &self.arguments,
            &self.site,
            &mut |message| {
                if warnEnabled() {
                    warning("HaplotypeCallerGenotypingEngine", format_args!("{message}"));
                }
            },
        )
    }
}
