//! DRAGstr gap penalties for processed PairHMM reads.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams, dragstr_read_str_analyzer::DragstrReadSTRAnalyzer,
    failure::HtsResult,
};

const GOP_AT_THE_END_OF_READ: u8 = 45;
const GCP_AT_THE_END_OF_READ: u8 = 10;
const MAX_GOP_IN_READ: f64 = 40.0;

pub struct DragstrPairHMMInputScoreImputator {
    params: DragstrParams,
}
pub struct DragstrScores {
    pub gop: Vec<u8>,
    pub gcp: Vec<u8>,
}

impl DragstrPairHMMInputScoreImputator {
    pub fn of(params: DragstrParams) -> Self {
        Self { params }
    }
    /// In native scoring the same GOP slice supplies insertion and deletion.
    pub fn impute(&self, bases: &[u8]) -> HtsResult<DragstrScores> {
        self.calculate(bases, |value| {
            Ok(rupicard_jdk::java::lang::math::round_f64(value) as u8)
        })
    }
    fn calculate(
        &self,
        bases: &[u8],
        mut round: impl FnMut(f64) -> HtsResult<u8>,
    ) -> HtsResult<DragstrScores> {
        let length = bases.len();
        let analyzer = DragstrReadSTRAnalyzer::ofBases(bases, self.params.maximumPeriod())?;
        let mut gop = Vec::with_capacity(length);
        let mut gcp = Vec::with_capacity(length);
        for i in 0..length as i32 - 1 {
            let period = analyzer.mostRepeatedPeriod(i)?;
            let repeats = analyzer.numberOfMostRepeats(i)?;
            gop.push(round(
                MAX_GOP_IN_READ.min(self.params.gop(period, repeats)?),
            )?);
            gcp.push(round(self.params.gcp(period, repeats)?)?);
        }
        gop.push(GOP_AT_THE_END_OF_READ);
        gcp.push(GCP_AT_THE_END_OF_READ);
        Ok(DragstrScores { gop, gcp })
    }
}

// The scoring trait reports failures when penalties are requested.
