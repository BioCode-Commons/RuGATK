//! Latent states in the order used by the read-orientation prior.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    nucleotide::Nucleotide,
    reference_types::{Failure, HtsResult},
};
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ArtifactState {
    F1R2_A,
    F1R2_C,
    F1R2_G,
    F1R2_T,
    F2R1_A,
    F2R1_C,
    F2R1_G,
    F2R1_T,
    HOM_REF,
    GERMLINE_HET,
    SOMATIC_HET,
    HOM_VAR,
}
use ArtifactState::*;
impl ArtifactState {
    pub(crate) const STATES: &[Self; 12] = &Self::getStates();

    pub(crate) fn getF1R2ArtifactStates() -> &'static [Self] {
        &Self::STATES[..F2R1_A.ordinal()]
    }
    pub(crate) fn getF2R1ArtifactStates() -> &'static [Self] {
        &Self::STATES[F2R1_A.ordinal()..HOM_REF.ordinal()]
    }
    pub fn getNonArtifactStates() -> &'static [Self] {
        &Self::STATES[HOM_REF.ordinal()..]
    }
    pub(crate) fn isArtifact(self) -> bool {
        self.ordinal() < Self::getNonArtifactStates()[0].ordinal()
    }
    pub fn setStatePrior(prior: &mut [f64], probability: f64, state: Self) {
        prior[state.ordinal()] = probability;
    }
    pub const fn getStates() -> [Self; 12] {
        [
            F1R2_A,
            F1R2_C,
            F1R2_G,
            F1R2_T,
            F2R1_A,
            F2R1_C,
            F2R1_G,
            F2R1_T,
            HOM_REF,
            GERMLINE_HET,
            SOMATIC_HET,
            HOM_VAR,
        ]
    }
    pub fn ordinal(self) -> usize {
        self as usize
    }
    pub fn getRevCompState(self) -> Self {
        if self.isArtifact() {
            Self::STATES[HOM_REF.ordinal() - 1 - self.ordinal()]
        } else {
            self
        }
    }
    pub fn getAltAlleleOfArtifact(self) -> Nucleotide {
        match self {
            F1R2_A | F2R1_A => Nucleotide::A,
            F1R2_C | F2R1_C => Nucleotide::C,
            F1R2_G | F2R1_G => Nucleotide::G,
            F1R2_T | F2R1_T => Nucleotide::T,
            _ => Nucleotide::X,
        }
    }
    pub fn getRefToRefArtifacts(base: Nucleotide) -> HtsResult<[Self; 2]> {
        if !base.isStandard() {
            return Err(Failure(
                2,
                format!("Invalid nucleotide given: {}", base.encodeAsString()),
            ));
        }
        Ok([
            Self::getF1R2StateForAlt(base)?,
            Self::getF2R1StateForAlt(base)?,
        ])
    }
    fn altIndex(base: Nucleotide) -> HtsResult<usize> {
        if !base.isStandard() {
            return Err(Failure(
                2,
                format!(
                    "Alt allele must be in {{A, C, G, T}} but got {}",
                    base.encodeAsString()
                ),
            ));
        }
        Ok(base.ordinal())
    }
    pub fn getF1R2StateForAlt(base: Nucleotide) -> HtsResult<Self> {
        Ok(Self::getF1R2ArtifactStates()[Self::altIndex(base)?])
    }
    pub fn getF2R1StateForAlt(base: Nucleotide) -> HtsResult<Self> {
        Ok(Self::getF2R1ArtifactStates()[Self::altIndex(base)?])
    }
}
