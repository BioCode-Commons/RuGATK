//! Truth-sensitivity output rows selected by GatherTranches.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, tranche::Tranche};
pub(crate) struct TruthSensitivityTranche {
    pub(crate) targetTruthSensitivity: f64,
    pub(crate) data: Tranche,
}
impl TruthSensitivityTranche {
    pub(crate) fn fromTranche(ts: f64, tranche: &Tranche) -> HtsResult<Self> {
        if ts < 0.0 || ts > 100.0 {
            return Err(crate::queryname_sam::exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                format!("Target FDR is unreasonable {}", rupicard_jdk::java::lang::double::toString(ts)),
            ));
        }
        Ok(Self { targetTruthSensitivity: ts, data: tranche.clone() })
    }
    pub(crate) fn getTrancheIndex(&self) -> f64 {
        self.targetTruthSensitivity
    }
    pub(crate) fn printHeader() -> &'static str {
        "# Variant quality score tranches file\n# Version number 5\ntargetTruthSensitivity,numKnown,numNovel,knownTiTv,novelTiTv,minVQSLod,filterName,model,accessibleTruthSites,callsAtTruthSites,truthSensitivity\n"
    }
}

#[path = "TruthSensitivityTranche/native.rs"]
pub(crate) mod native;
