//! DRAGstr gap penalties for processed PairHMM reads.
#![allow(non_snake_case)]
use crate::{
    dragstr_params::DragstrParams, dragstr_read_str_analyzer::DragstrReadSTRAnalyzer,
    failure::HtsResult,
};
#[cfg(feature = "htsjdk-jni")]
use crate::{
    pairhmm_input_score_imputation::PairHMMInputScoreImputation,
    pairhmm_input_score_imputator::{PairHMMInputScoreImputator, PairHMMRead},
    reference_types::DetailedFailure,
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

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
    #[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
    pub fn impute(&self, bases: &[u8]) -> HtsResult<DragstrScores> {
        self.calculate(bases, |value| {
            Ok(rupicard_jdk::java::lang::math::round_f64(value) as u8)
        })
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn imputeBases(&self, env: &mut JNIEnv, bases: &[u8]) -> HtsResult<DragstrScores> {
        let math = env.find_class("java/lang/Math")?;
        let math = env.auto_local(math);
        self.calculate(bases, |value: f64| -> HtsResult<u8> {
            Ok(env
                .call_static_method(&*math, "round", "(D)J", &[value.into()])?
                .j()? as u8)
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
#[cfg(feature = "htsjdk-jni")]
struct Imputation(HtsResult<DragstrScores>);
#[cfg(feature = "htsjdk-jni")]
impl Imputation {
    fn scores(&self) -> HtsResult<&DragstrScores> {
        self.0
            .as_ref()
            .map_err(|e| DetailedFailure(e.0, e.1.clone(), e.2.clone()))
    }
}
#[cfg(feature = "htsjdk-jni")]
impl PairHMMInputScoreImputation for Imputation {
    fn delOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(self.scores()?.gop.clone())
    }
    fn insOpenPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(self.scores()?.gop.clone())
    }
    fn gapContinuationPenalties(&mut self) -> HtsResult<Vec<u8>> {
        Ok(self.scores()?.gcp.clone())
    }
}
#[cfg(feature = "htsjdk-jni")]
impl PairHMMInputScoreImputator for DragstrPairHMMInputScoreImputator {
    fn impute(&self, mut read: PairHMMRead<'_, '_>) -> impl PairHMMInputScoreImputation {
        Imputation(
            read.0
                .getBasesNoCopy()
                .and_then(|bases| self.imputeBases(read.0.env, &bases)),
        )
    }
}
