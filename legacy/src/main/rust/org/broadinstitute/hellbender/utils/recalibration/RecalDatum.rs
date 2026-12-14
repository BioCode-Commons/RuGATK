//! Observation and mismatch updates used by the BQSR engine.
#![allow(non_snake_case)]
const MULTIPLIER: f64 = 100000.0;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum DatumError {
    NegativeObservations,
    NegativeMismatches,
    NegativeReportedQuality,
}

#[derive(Debug, Clone, Copy)]
pub struct RecalDatum {
    pub numObservations: i64,
    /// Original internal representation, including the scaling applied by GATK.
    pub numMismatches: f64,
    pub reportedQuality: f64,
    pub empiricalQuality: i32,
}

impl RecalDatum {
    pub fn new(
        numObservations: i64,
        numMismatches: f64,
        reportedQuality: i8,
    ) -> Result<Self, DatumError> {
        if numObservations < 0 {
            return Err(DatumError::NegativeObservations);
        }
        if numMismatches < 0.0 {
            return Err(DatumError::NegativeMismatches);
        }
        if reportedQuality < 0 {
            return Err(DatumError::NegativeReportedQuality);
        }
        Ok(Self {
            numObservations,
            numMismatches: numMismatches * MULTIPLIER,
            reportedQuality: f64::from(reportedQuality),
            empiricalQuality: -1,
        })
    }

    pub fn increment(&mut self, observations: i64, mismatches: f64) {
        self.numObservations = self.numObservations.wrapping_add(observations);
        self.numMismatches += mismatches * MULTIPLIER;
        self.empiricalQuality = -1;
    }
}

/// Read the original cached quality before requesting its calculation with the supplied prior.
pub fn getEmpiricalQuality<E>(
    empiricalQuality: i32,
    priorQualityScore: f64,
    calculate: impl FnOnce(f64) -> Result<i32, E>,
) -> Result<f64, E> {
    let quality = if empiricalQuality == -1 {
        calculate(priorQualityScore)?
    } else {
        empiricalQuality
    };
    Ok(f64::from(quality))
}
