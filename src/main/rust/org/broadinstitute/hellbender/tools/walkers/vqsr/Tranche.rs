//! Shared tranche fields and rendering used by GatherTranches.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::variant_recalibrator_argument_collection::Mode;
use std::cmp::Ordering;
#[derive(Clone, Debug, Default)]
pub(crate) struct Tranche {
    pub(crate) minVQSLod: f64,
    pub(crate) knownTiTv: f64,
    pub(crate) novelTiTv: f64,
    pub(crate) numKnown: i64,
    pub(crate) numNovel: i64,
    pub(crate) accessibleTruthSites: i32,
    pub(crate) callsAtTruthSites: i32,
}
impl Tranche {
    pub(crate) fn getTruthSensitivity(&self) -> f64 {
        if self.accessibleTruthSites > 0 {
            f64::from(self.callsAtTruthSites) / f64::from(self.accessibleTruthSites)
        } else {
            0.0
        }
    }
    pub(crate) fn validate(&self, name: Option<&str>) -> HtsResult<()> {
        if self.numKnown < 0 || self.numNovel < 0 {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Invalid tranche {} - no. variants is < 0 : known {} novel {}", name.unwrap_or("null"),self.numKnown,self.numNovel)));
        }
        if name.is_none() {
            return Err(Failure(3,"org.broadinstitute.hellbender.exceptions.GATKException: BUG -- name cannot be null".into()));
        }
        Ok(())
    }
}
pub(crate) fn doubleCompare(x: f64, y: f64) -> Ordering {
    let canonical = |v: f64| if v.is_nan() { f64::NAN } else { v };
    canonical(x).total_cmp(&canonical(y))
}

fn bad(msg: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {msg}"))
}
pub(crate) type Bindings<'a> = std::collections::HashMap<&'a str, &'a str>;
#[path = "Tranche/native.rs"]
pub(crate) mod native;
fn field<'a>(m: &Bindings<'a>, key: &str, default: Option<&'a str>) -> HtsResult<&'a str> {
    m.get(key).copied().or(default).ok_or_else(|| {
        bad(format!(
            "Malformed tranches file.  Missing required key {key}"
        ))
    })
}
