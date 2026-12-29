//! Standard non-DRAGstr PairHMM scoring for indexed haplotypes.
//! Raw scores, normalized matrices and retained evidence are exposed separately.

pub const HMM_BASE_QUALITIES_TAG: &str = "HMMQuals";

#[derive(Clone, Copy)]
pub enum PCRErrorModel {
    NONE,
    HOSTILE,
    AGGRESSIVE,
    CONSERVATIVE,
}
impl PCRErrorModel {
    pub fn getRateFactor(self) -> f64 {
        match self {
            Self::NONE => 0.0,
            Self::HOSTILE => 1.0,
            Self::AGGRESSIVE => 2.0,
            Self::CONSERVATIVE => 3.0,
        }
    }
    pub fn hasRateFactor(self) -> bool {
        self.getRateFactor() != 0.0
    }
}

pub const DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR: f64 = 1.0;

#[derive(Clone, Copy)]
pub struct ReadLikelihoodOptions {
    pub log10globalReadMismappingRate: f64,
    pub symmetricallyNormalizeAllelesToReference: bool,
    pub dynamicDisqualification: bool,
    pub expectedErrorRatePerBase: f64,
    pub readDisqualificationScale: f64,
}
impl Default for ReadLikelihoodOptions {
    fn default() -> Self {
        Self {
            log10globalReadMismappingRate: -4.5,
            symmetricallyNormalizeAllelesToReference: true,
            dynamicDisqualification: false,
            expectedErrorRatePerBase:
                crate::read_likelihood_calculation_engine::DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            readDisqualificationScale: DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR,
        }
    }
}
