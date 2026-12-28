//! FilterMutectCalls on a local human somatic WGS callset.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::infoEnabled,
    failure::{Failure, HtsResult},
    m2_filters_argument_collection::M2FiltersArgumentCollection,
    mutect2_filtering_engine_native::{FilteringPasses, Mutect2FilteringEngine},
    queryname_sam::exception,
    reference_context_native::ReferenceContext,
    somatic_clustering_model::SomaticClusteringModel,
    threshold_calculator_native::ThresholdCalculator,
    variant_walker::native::user,
    variant_walker_base_native::{writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{writer::VariantContextWriter, VariantContext},
    vcf::VCFHeader,
};
use std::path::Path;

#[path = "FilterMutectCalls/native_cli.rs"]
mod native_cli;
pub use native_cli::run_cli;

pub const FILTERING_STATS_LONG_NAME: &str = "filtering-stats";
pub const FILTERING_STATUS_VCF_KEY: &str = "filtering_status";
pub const FILTERING_STATS_EXTENSION: &str = ".filteringStats.tsv";
const NUMBER_OF_LEARNING_PASSES: i32 = 2;

const fn numberOfPasses() -> i32 {
    NUMBER_OF_LEARNING_PASSES + 2
}

fn invalidPass(n: i32) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException",
        format!("This walker should never reach (zero-indexed) pass {n}"),
    )
}

fn nthPassApply(
    engine: &mut FilteringPasses<'_>,
    writer: &mut dyn VariantContextWriter,
    variant: VariantContext,
    n: i32,
) -> HtsResult<()> {
    if n < 0 {
        return Err(exception("java.lang.IllegalArgumentException", "Passes must start at the 0th pass."));
    }
    if n <= NUMBER_OF_LEARNING_PASSES {
        engine.accumulateData(&variant)
    } else if n == NUMBER_OF_LEARNING_PASSES + 1 {
        writer.add(engine.applyFiltersAndAccumulateOutputStats(variant)?).map_err(writerError)
    } else {
        Err(invalidPass(n))
    }
}

fn afterNthPass(
    engine: &mut FilteringPasses<'_>,
    filteringStats: &Path,
    n: i32,
) -> HtsResult<()> {
    if n < NUMBER_OF_LEARNING_PASSES {
        engine.learnParameters()
    } else if n == NUMBER_OF_LEARNING_PASSES {
        // Recompute the decision threshold using exactly the model that
        // will score the final pass. No parameter updates at this point.
        engine.learnThreshold()
    } else if n == NUMBER_OF_LEARNING_PASSES + 1 {
        engine.writeFilteringStats(filteringStats)
    } else {
        Err(invalidPass(n))
    }
}

/// The caller has already written the output header and owns closeTool.
/// All model and filter state is local to this invocation. None of the
/// filters in this path consumes GATK's process-wide random generator.
pub(crate) fn run_native(
    walker: &mut VariantWalkerBase,
    reference: &mut ReferenceContext,
    writer: &mut dyn VariantContextWriter,
    output_header: &VCFHeader,
    mut args: M2FiltersArgumentCollection,
    stats: &Path,
    filtering_stats: &Path,
) -> HtsResult<()> {
    let threshold = ThresholdCalculator::new(
        args.thresholdStrategy, args.initialPosteriorThreshold, args.maxFalsePositiveRate, args.fScoreBeta,
    );
    let model = SomaticClusteringModel::withStats(
        args.getLogSnvPrior(), args.getLogIndelPrior(), args.initialLogPriorOfVariantVersusArtifact, stats,
    )?;
    let engine = Mutect2FilteringEngine::fromHeader(output_header);
    let filters = engine.buildFiltersList(&mut args, &model, reference)?;
    let mut passes = FilteringPasses::new(&engine, &filters, &model, threshold);

    // Check absence after building filters. In particular an invalid prior
    // file takes precedence over a missing Mutect2 stats file.
    if !stats.exists() {
        return Err(user(format!(
            "Mutect stats table {} not found.  When Mutect2 outputs a file calls.vcf it also creates a calls.vcf.stats file.  Perhaps this file was not moved along with the vcf, or perhaps it was not delocalized from a virtual machine while running in the cloud.",
            stats.display(),
        )));
    }
    for n in 0..numberOfPasses() {
        if infoEnabled() {
            eprintln!("INFO  FilterMutectCalls - Starting pass {n} through the variants");
        }
        walker.traverseWithReadAhead(|vc| nthPassApply(&mut passes, writer, vc, n))?;
        if infoEnabled() {
            eprintln!("INFO  FilterMutectCalls - Finished pass {n} through the variants");
        }
        afterNthPass(&mut passes, filtering_stats, n)?;
    }
    Ok(())
}
