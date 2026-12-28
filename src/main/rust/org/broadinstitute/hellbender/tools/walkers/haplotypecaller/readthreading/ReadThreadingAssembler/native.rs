//! Settings and input preparation for GATK 4.7 local assembly.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    read_threading_assembler_argument_collection::ReadThreadingAssemblerArgumentCollection as Arguments,
};
use rupicard_jdk::java::io::file::{absolute, file_name};
use std::{
    collections::BTreeMap, fmt::Write as _, fs::File, io::Write as _, path::PathBuf, sync::Mutex,
};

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
#[derive(Clone, Debug)]
pub struct DebugHistograms {
    pub graphHaplotypeHistogramPath: PathBuf,
    pub haplotypeHistogram: BTreeMap<i32, i32>,
    pub kmersUsedHistogram: BTreeMap<i32, i32>,
}

impl DebugHistograms {
    // These two Histogram(1.0) inputs are integers. Their bin keys are
    // unchanged, and the upstream "%.0f" renders the keys without a fraction.
    fn add(counts: &mut BTreeMap<i32, i32>, key: i32) {
        let count = counts.entry(key).or_default();
        *count = count.wrapping_add(1);
    }

    fn toString(counts: &BTreeMap<i32, i32>) -> String {
        if counts.is_empty() {
            return "NaN".into();
        }
        let mut line = String::new();
        for (key, count) in counts {
            if !line.is_empty() {
                line.push(',');
            }
            let _ = write!(line, "{key},{count}");
        }
        line
    }

    fn printDebugHistograms(&self) -> HtsResult<()> {
        let path = &self.graphHaplotypeHistogramPath;
        let mut writer = File::create(path).map_err(|e| {
            let full = absolute(path).unwrap_or_else(|_| path.display().to_string());
            let message = e.to_string();
            let reason = message.split(" (os error ").next().unwrap_or(&message);
            let detail = if path.as_os_str().as_encoded_bytes().contains(&0) {
                "Invalid file path".to_owned()
            } else {
                format!("{} ({reason})", path.display())
            };
            Failure(2, format!("Couldn't write file {full} because exception {detail}"))
        })?;
        // PrintStream records I/O errors after opening. GATK does not call
        // checkError() on this diagnostic stream.
        let _ = writeln!(writer, "Histogram over the number of haplotypes recovered per active region:");
        let _ = writeln!(writer, "{}", Self::toString(&self.haplotypeHistogram));
        let _ = writeln!(writer, "\nHistogram over the average kmer size used for assembly:");
        let _ = writeln!(writer, "{}", Self::toString(&self.kmersUsedHistogram));
        Ok(())
    }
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
    pub debugOutput: Option<Box<Mutex<DebugHistograms>>>,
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
        // This option is a String passed through java.io.File, not a GATKPath.
        let path = match file.to_str() {
            Some(text) => PathBuf::from(file_name(text)),
            None => file,
        };
        self.debugOutput = Some(Box::new(Mutex::new(DebugHistograms {
            graphHaplotypeHistogramPath: path,
            haplotypeHistogram: BTreeMap::new(),
            kmersUsedHistogram: BTreeMap::new(),
        })));
    }

    pub fn printDebugHistograms(&self) -> HtsResult<()> {
        if let Some(output) = &self.debugOutput {
            output.lock().unwrap_or_else(|e| e.into_inner()).printDebugHistograms()?;
        }
        Ok(())
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "prepare.rs"]
mod prepare;
#[cfg(not(feature = "htsjdk-jni"))]
pub use prepare::{LocalAssembly, LocalAssemblyInput, ThreadingRead};

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "event_map_output.rs"]
mod event_map_output;
#[cfg(not(feature = "htsjdk-jni"))]
pub(crate) use event_map_output::AssembledEventMapVariants;

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "graph.rs"]
mod graph;

#[cfg(not(feature = "htsjdk-jni"))]
#[path = "assembly.rs"]
mod assembly;
