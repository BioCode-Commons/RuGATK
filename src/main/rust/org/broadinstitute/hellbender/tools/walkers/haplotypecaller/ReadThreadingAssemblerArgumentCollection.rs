//! Shared settings for constructing and pruning the standard read-threading graph.
#[derive(Clone)]
pub struct ReadThreadingAssemblerArgumentCollection {
    pub kmerSizes: Vec<i32>,
    pub dontIncreaseKmerSizesForCycles: bool,
    pub allowNonUniqueKmersInRef: bool,
    pub numPruningSamples: i32,
    pub minPruneFactor: i32,
    pub minDanglingBranchLength: i32,
    pub minMatchingBasesToDanglingEndRecovery: i32,
    pub maxNumHaplotypesInPopulation: i32,
    pub initialErrorRateForPruning: f64,
    pub pruningLogOddsThreshold: f64,
    pub pruningSeedingLogOddsThreshold: f64,
    pub maxUnprunedVariants: i32,
    pub enableLegacyGraphCycleDetection: bool,
    pub recoverAllDanglingBranches: bool,
    pub pileupErrorCorrectionLogOdds: f64,
    pub errorCorrectReads: bool,
    pub kmerLengthForReadErrorCorrection: i32,
    pub minObservationsForKmerToBeSolid: i32,
}
impl ReadThreadingAssemblerArgumentCollection {
    fn withLog10(log10: f64) -> Self {
        Self {
            kmerSizes: vec![10, 25],
            dontIncreaseKmerSizesForCycles: false,
            allowNonUniqueKmersInRef: false,
            numPruningSamples: 1,
            minPruneFactor: 2,
            minDanglingBranchLength: 4,
            minMatchingBasesToDanglingEndRecovery: -1,
            maxNumHaplotypesInPopulation: 128,
            initialErrorRateForPruning: 0.001,
            pruningLogOddsThreshold: log10,
            pruningSeedingLogOddsThreshold: 4.0 * log10,
            maxUnprunedVariants: 100,
            enableLegacyGraphCycleDetection: false,
            recoverAllDanglingBranches: false,
            pileupErrorCorrectionLogOdds: f64::NEG_INFINITY,
            errorCorrectReads: false,
            kmerLengthForReadErrorCorrection: 25,
            minObservationsForKmerToBeSolid: 20,
        }
    }
}
impl Default for ReadThreadingAssemblerArgumentCollection {
    fn default() -> Self {
        Self::withLog10(std::f64::consts::LN_10)
    }
}

impl ReadThreadingAssemblerArgumentCollection {
    /// Keep the tool-specific pruning policy on each caller. All common
    /// numerical, collection and error correction options have one binder.
    pub(crate) fn bindAssemblyOptions(
        &mut self,
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    ) -> crate::failure::HtsResult<()> {
        use crate::{
            assembly_region_argument_collection::{double, integer},
            failure::HtsResult,
            variant_walker_base_native::enabled,
        };
        let opts = self;
        if args.has("kmer-size") {
            opts.kmerSizes = args
                .values("kmer-size")
                .iter()
                .map(|s| crate::apply_bqsr_unique_arguments::integer("kmer-size", s))
                .collect::<HtsResult<Vec<_>>>()?;
        }
        opts.dontIncreaseKmerSizesForCycles = enabled(
            args,
            "dont-increase-kmer-sizes-for-cycles",
            opts.dontIncreaseKmerSizesForCycles,
        );
        opts.allowNonUniqueKmersInRef = enabled(
            args,
            "allow-non-unique-kmers-in-ref",
            opts.allowNonUniqueKmersInRef,
        );
        opts.numPruningSamples = integer(args, "num-pruning-samples", opts.numPruningSamples)?;
        opts.minDanglingBranchLength = integer(
            args,
            "min-dangling-branch-length",
            opts.minDanglingBranchLength,
        )?;
        opts.recoverAllDanglingBranches = enabled(
            args,
            "recover-all-dangling-branches",
            opts.recoverAllDanglingBranches,
        );
        opts.maxNumHaplotypesInPopulation = integer(
            args,
            "max-num-haplotypes-in-population",
            opts.maxNumHaplotypesInPopulation,
        )?;
        opts.minPruneFactor = integer(args, "min-pruning", opts.minPruneFactor)?;
        opts.initialErrorRateForPruning = double(
            args,
            "adaptive-pruning-initial-error-rate",
            opts.initialErrorRateForPruning,
        )?;
        opts.pruningLogOddsThreshold =
            double(args, "pruning-lod-threshold", opts.pruningLogOddsThreshold)?;
        opts.pruningSeedingLogOddsThreshold = double(
            args,
            "pruning-seeding-lod-threshold",
            opts.pruningSeedingLogOddsThreshold,
        )?;
        opts.maxUnprunedVariants =
            integer(args, "max-unpruned-variants", opts.maxUnprunedVariants)?;
        opts.enableLegacyGraphCycleDetection = enabled(
            args,
            "enable-legacy-graph-cycle-detection",
            opts.enableLegacyGraphCycleDetection,
        );
        opts.minMatchingBasesToDanglingEndRecovery = integer(
            args,
            "num-matching-bases-in-dangling-end-to-recover",
            opts.minMatchingBasesToDanglingEndRecovery,
        )?;
        opts.errorCorrectReads = enabled(args, "error-correct-reads", opts.errorCorrectReads);
        opts.pileupErrorCorrectionLogOdds = double(
            args,
            "error-correction-log-odds",
            opts.pileupErrorCorrectionLogOdds,
        )?;
        opts.kmerLengthForReadErrorCorrection = integer(
            args,
            "kmer-length-for-read-error-correction",
            opts.kmerLengthForReadErrorCorrection,
        )?;
        opts.minObservationsForKmerToBeSolid = integer(
            args,
            "min-observations-for-kmer-to-be-solid",
            opts.minObservationsForKmerToBeSolid,
        )?;
        Ok(())
    }
}
