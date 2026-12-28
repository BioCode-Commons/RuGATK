//! Rolling state shared by the scalar PairHMM and PDPairHMM kernels.
//! Both Java matrix dispatchers request a fresh calculation at column zero.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatDecimals,
    failure::HtsResult,
    pairhmm_model_native::{qualToTransProbs, Transitions},
    queryname_sam::exception,
};

#[derive(Default, Clone, Copy)]
pub(crate) struct State {
    pub matched: f64,
    pub inserted: f64,
    pub deleted: f64,
}

#[derive(Default)]
pub struct N2MemoryPairHMM {
    pub(crate) maxReadLength: i32,
    pub(crate) maxHaplotypeLength: i32,
    pub(crate) row: Vec<State>,
    pub(crate) transition: Vec<Transitions>,
    pub(crate) doNotUseTristateCorrection: bool,
    pub(crate) constantsAreInitialized: bool,
    pub(crate) initialized: bool,
}

impl N2MemoryPairHMM {
    pub fn doNotUseTristateCorrection(&mut self) {
        self.doNotUseTristateCorrection = true;
    }
    pub fn initialize(&mut self, readMaxLength: i32, haplotypeMaxLength: i32) -> HtsResult<()> {
        if haplotypeMaxLength <= 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("haplotypeMaxLength must be > 0 but got {haplotypeMaxLength}"),
            ));
        }
        let read = readMaxLength.wrapping_add(1);
        let hap = haplotypeMaxLength.wrapping_add(1);
        for length in [read, hap] {
            if length < 0 {
                return Err(exception(
                    "java.lang.NegativeArraySizeException",
                    length.to_string(),
                ));
            }
        }
        self.maxReadLength = readMaxLength;
        self.maxHaplotypeLength = haplotypeMaxLength;
        self.row.resize(hap as usize, State::default());
        self.transition.clear();
        self.transition
            .resize(readMaxLength.max(0) as usize, Transitions::default());
        self.constantsAreInitialized = false;
        self.initialized = true;
        Ok(())
    }

    pub(crate) fn initializeProbabilities(
        &mut self,
        insertionGOP: &[u8],
        deletionGOP: &[u8],
        overallGCP: &[u8],
    ) -> HtsResult<()> {
        for (i, t) in self.transition[..insertionGOP.len()].iter_mut().enumerate() {
            *t = qualToTransProbs(insertionGOP[i], deletionGOP[i], overallGCP[i])?;
        }
        self.constantsAreInitialized = true;
        Ok(())
    }
}
// Equality covers every immutable input consumed by the PairHMM kernels.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct Read<'a> {
    pub bases: &'a [u8],
    pub quals: &'a [u8],
    pub insertionGOP: &'a [u8],
    pub deletionGOP: &'a [u8],
    pub overallGCP: &'a [u8],
}

pub struct Likelihood {
    pub finalSumProbabilities: f64,
    pub log10Likelihood: f64,
}

impl N2MemoryPairHMM {
    pub(crate) fn validateInput(&self, cols: usize, read: Read<'_>) -> HtsResult<()> {
        let n = read.bases.len();
        if !self.initialized {
            return Err(exception(
                "java.lang.IllegalStateException",
                "Must call initialize before calling computeReadLikelihoodGivenHaplotypeLog10",
            ));
        }
        if cols > self.maxHaplotypeLength as usize {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "Haplotype bases is too long, got {cols} but max is {}",
                    self.maxHaplotypeLength
                ),
            ));
        }
        if self.maxReadLength < 0 || n > self.maxReadLength as usize {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "readBases is too long, got {n} but max is {}",
                    self.maxReadLength
                ),
            ));
        }
        for (values, name) in [
            (read.quals, "read quals"),
            (read.insertionGOP, "read insertion quals"),
            (read.deletionGOP, "read deletion quals"),
            (read.overallGCP, "overall GCP"),
        ] {
            if values.len() != n {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Read bases and {name} aren't the same size: {n} vs {}",
                        values.len()
                    ),
                ));
            }
        }

        Ok(())
    }
    pub(crate) fn prepareTransitions(
        &mut self,
        read: Read<'_>,
        recacheReadValues: bool,
    ) -> HtsResult<()> {
        if !self.constantsAreInitialized || recacheReadValues {
            self.initializeProbabilities(read.insertionGOP, read.deletionGOP, read.overallGCP)?;
        }

        Ok(())
    }
}

pub(crate) fn checked(
    value: f64,
    haplotypeBases: &[u8],
    read: Read<'_>,
    name: &str,
) -> HtsResult<f64> {
    if !(value <= 0.0) {
        let text = if value.is_nan() {
            "NaN".into()
        } else if value.is_infinite() {
            "Infinity".into()
        } else {
            formatDecimals::<6>(value)
        };
        return Err(exception("java.lang.IllegalStateException",format!(
                "PairHMM Log Probability cannot be greater than 0: haplotype: {}, read: {}, result: {text}, PairHMM: {name}",
                String::from_utf8_lossy(haplotypeBases),String::from_utf8_lossy(read.bases))));
    }
    Ok(value)
}
