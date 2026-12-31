//! Settings and input preparation for GATK 4.7 local assembly.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection as Arguments,
};
use crate::histogram::Histogram;
use std::{cell::RefCell, path::PathBuf};

#[derive(Clone, Debug)]
pub enum ChainPruner {
    Adaptive {
        initialErrorProbability: f64,
        logOddsThreshold: f64,
        seedingLogOddsThreshold: f64,
        maxUnprunedVariants: i32,
    },
    LowWeight {
        pruneFactor: i32,
    },
}

/// Histogram(1.0) stores the counts for integral haplotype counts and k values.
#[derive(Clone)]
pub struct DebugHistograms {
    pub graphHaplotypeHistogramPath: PathBuf,
    pub haplotypeHistogram: RefCell<Histogram>,
    pub kmersUsedHistogram: RefCell<Histogram>,
}

pub struct ReadThreadingAssembler {
    pub smithWatermanImplementation: crate::smith_waterman::Implementation,
    pub kmerSizes: Vec<i32>,
    pub dontIncreaseKmerSizesForCycles: bool,
    pub allowNonUniqueKmersInRef: bool,
    pub generateSeqGraph: bool,
    pub recoverHaplotypesFromEdgesNotCoveredInJunctionTrees: bool,
    pub numPruningSamples: i32,
    pub numBestHaplotypesPerGraph: i32,
    pub pruneBeforeCycleCounting: bool,
    pub removePathsNotConnectedToRef: bool,
    pub justReturnRawGraph: bool,
    pub debug: bool,
    pub debugGraphTransformations: bool,
    pub recoverDanglingBranches: bool,
    pub recoverAllDanglingBranches: bool,
    pub minDanglingBranchLength: i32,
    pub minBaseQualityToUseInAssembly: i8,
    pub pruneFactor: i32,
    pub chainPruner: ChainPruner,
    pub minMatchingBasesToDanglingEndRecovery: i32,
    pub graphOutputPath: Option<PathBuf>,
    pub debugOutput: Option<DebugHistograms>,
}
impl ReadThreadingAssembler {
    pub fn new(
        args: &Arguments,
        pruneFactor: i32,
        useAdaptivePruning: bool,
        useLinkedDebruijnGraphs: bool,
        mut logError: impl FnMut(&str),
    ) -> HtsResult<Self> {
        if args.maxNumHaplotypesInPopulation < 1 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "numBestHaplotypesPerGraph should be >= 1 but got {}",
                    args.maxNumHaplotypesInPopulation
                ),
            ));
        }
        let mut kmerSizes = args.kmerSizes.clone();
        kmerSizes.sort_unstable();
        if useLinkedDebruijnGraphs {
            logError("JunctionTreeLinkedDeBruijnGraph is enabled.\n This is an experimental assembly graph mode that has not been fully validated\n\n");
        }
        let chainPruner = if useAdaptivePruning {
            if args.initialErrorRateForPruning <= 0.0 || args.initialErrorRateForPruning.is_nan() {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    "Must have positive error probability",
                ));
            }
            ChainPruner::Adaptive {
                initialErrorProbability: args.initialErrorRateForPruning,
                logOddsThreshold: args.pruningLogOddsThreshold,
                seedingLogOddsThreshold: args.pruningSeedingLogOddsThreshold,
                maxUnprunedVariants: args.maxUnprunedVariants,
            }
        } else {
            if pruneFactor < 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!("pruneFactor must be >= 0 but got {pruneFactor}"),
                ));
            }
            ChainPruner::LowWeight { pruneFactor }
        };
        Ok(Self {
            smithWatermanImplementation: crate::smith_waterman::Implementation::default(),
            kmerSizes,
            dontIncreaseKmerSizesForCycles: args.dontIncreaseKmerSizesForCycles,
            allowNonUniqueKmersInRef: args.allowNonUniqueKmersInRef,
            generateSeqGraph: !useLinkedDebruijnGraphs,
            recoverHaplotypesFromEdgesNotCoveredInJunctionTrees: true,
            numPruningSamples: args.numPruningSamples,
            numBestHaplotypesPerGraph: args.maxNumHaplotypesInPopulation,
            pruneBeforeCycleCounting: !args.enableLegacyGraphCycleDetection,
            removePathsNotConnectedToRef: true,
            justReturnRawGraph: false,
            debug: false,
            debugGraphTransformations: false,
            recoverDanglingBranches: true,
            recoverAllDanglingBranches: false,
            minDanglingBranchLength: 0,
            minBaseQualityToUseInAssembly: 10,
            pruneFactor,
            chainPruner,
            minMatchingBasesToDanglingEndRecovery: args.minMatchingBasesToDanglingEndRecovery,
            graphOutputPath: None,
            debugOutput: None,
        })
    }
    pub fn setDebugGraphTransformations(&mut self, enabled: bool) {
        self.debugGraphTransformations = enabled;
    }
    pub fn setRecoverDanglingBranches(&mut self, enabled: bool) {
        self.recoverDanglingBranches = enabled;
    }
    pub fn setRecoverAllDanglingBranches(&mut self, enabled: bool) {
        self.recoverAllDanglingBranches = enabled;
        self.recoverDanglingBranches = true;
    }
    pub fn setMinDanglingBranchLength(&mut self, length: i32) {
        self.minDanglingBranchLength = length;
    }
    pub fn setArtificialHaplotypeRecoveryMode(&mut self, disable: bool) -> HtsResult<()> {
        if disable {
            // The original condition and its diagnostic have opposite polarity.
            if !self.generateSeqGraph {
                return Err(Failure(2,"Argument '--experimental-dangling-branch-recover' requires '--linked-de-bruijn-graph' to be set".into()));
            }
            self.recoverHaplotypesFromEdgesNotCoveredInJunctionTrees = false;
        }
        Ok(())
    }
    pub fn setGraphWriter(&mut self, file: PathBuf) {
        self.graphOutputPath = Some(file);
    }
    pub fn setDebugHistogramOutput(&mut self, file: PathBuf) {
        self.debugOutput = Some(DebugHistograms {
            graphHaplotypeHistogramPath: file,
            haplotypeHistogram: RefCell::new(Histogram::withBinSize(1.0)),
            kmersUsedHistogram: RefCell::new(Histogram::withBinSize(1.0)),
        });
    }
    fn recordKmerSize(&self, size: i32) -> HtsResult<()> {
        if let Some(stats) = &self.debugOutput {
            stats.kmersUsedHistogram.borrow_mut().add(f64::from(size))?;
        }
        Ok(())
    }
    pub fn printDebugHistograms(&self) -> HtsResult<()> {
        let Some(stats) = &self.debugOutput else { return Ok(()) };
        let path = &stats.graphHaplotypeHistogramPath;
        let text = format!(
            "Histogram over the number of haplotypes recovered per active region:\n{}\n\nHistogram over the average kmer size used for assembly:\n{}\n",
            stats.haplotypeHistogram.borrow().toString()?,
            stats.kmersUsedHistogram.borrow().toString()?,
        );
        std::fs::write(path, text).map_err(|error| {
            let absolute = std::path::absolute(path).unwrap_or_else(|_| path.clone());
            let reason = error.to_string();
            let reason = reason.split(" (os error ").next().unwrap_or(&reason);
            Failure(2, format!("Couldn't write file {} because exception {} ({reason})", absolute.display(), path.display()))
        })
    }
}

#[path = "ReadThreadingAssembler/prepare.rs"]
mod prepare;
pub use prepare::{LocalAssembly, LocalAssemblyInput, ThreadingRead};

#[path = "ReadThreadingAssembler/graph.rs"]
mod graph;

#[path = "ReadThreadingAssembler/assembly.rs"]
mod assembly;
