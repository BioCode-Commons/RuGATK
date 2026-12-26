//! Truth-sensitivity output rows selected by GatherTranches.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, tranche::Tranche};
#[cfg(feature = "htsjdk-jni")]
use crate::failure::Failure;
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JString, JNIEnv};
pub(crate) struct TruthSensitivityTranche {
    pub(crate) targetTruthSensitivity: f64,
    pub(crate) data: Tranche,
}
impl TruthSensitivityTranche {
    #[cfg(feature = "htsjdk-jni")]
    pub(crate) fn new(env: &mut JNIEnv, ts: f64, tranche: &Tranche) -> HtsResult<Self> {
        if !ts.is_nan() && !(0.0..=100.0).contains(&ts) {
            let s = JString::from(
                env.call_static_method(
                    "java/lang/Double",
                    "toString",
                    "(D)Ljava/lang/String;",
                    &[ts.into()],
                )?
                .l()?,
            );
            let s: String = env.get_string(&s)?.into();
            let owner = "org.broadinstitute.hellbender.tools.walkers.vqsr.TruthSensitivityTranche";
            use crate::java_stack_trace::Site;
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Target FDR is unreasonable {s}")).at_runtime(&[Site::new(owner,"<init>","TruthSensitivityTranche.java",54),Site::new(owner,"<init>","TruthSensitivityTranche.java",38)]));
        }
        Ok(Self {
            targetTruthSensitivity: ts,
            data: tranche.clone(),
        })
    }
    #[cfg(feature = "jvm-free")]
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

#[cfg(feature = "jvm-free")]
#[path = "TruthSensitivityTranche/native.rs"]
pub(crate) mod native;
