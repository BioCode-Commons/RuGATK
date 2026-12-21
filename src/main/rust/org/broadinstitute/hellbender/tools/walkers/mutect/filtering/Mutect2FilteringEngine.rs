//! Static tumor log odds conversion used by OriginalAlignment.
#![allow(non_snake_case)]
use crate::{gatk_vcf_constants as keys, reference_types::HtsResult, variant_context_getters};
use crate::java_stack_trace::{AtJavaSite, Site};
use jni::{objects::JObject, JNIEnv};

pub enum Mutect2FilteringEngine {}

impl Mutect2FilteringEngine {
    pub fn getTumorLogOdds(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Option<Vec<f64>>> {
        let Some(mut odds) = variant_context_getters::getVariantAttributeAsDoubleArray(
            env,
            vc,
            keys::TUMOR_LOG_10_ODDS_KEY,
        ).at_pending(env, Site::new(
            "org.broadinstitute.hellbender.tools.walkers.mutect.filtering.Mutect2FilteringEngine",
            "getTumorLogOdds", "Mutect2FilteringEngine.java", 124,
        ))? else {
            return Ok(None);
        };
        static LOG_10: std::sync::OnceLock<f64> = std::sync::OnceLock::new();
        if LOG_10.get().is_none() {
            let _ = LOG_10.set(crate::natural_log_utils::unary(env, "log", 10.)?);
        }
        let log_10 = *LOG_10.get().expect("JDK Math.log(10)");
        for odds in &mut odds {
            *odds *= log_10;
        }
        Ok(Some(odds))
    }
}
