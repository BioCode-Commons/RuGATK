//! Arithmetic in InbreedingCoeff.calculateIC from GATK 4.7.0.0.
#![allow(non_snake_case)]

pub fn calculateIC(ref_count: f64, het_count: f64, hom_count: f64, sample_count: i32) -> f64 {
    let p = (2.0 * ref_count + het_count) / (2.0 * (ref_count + het_count + hom_count));
    let q = 1.0 - p;
    let expected_hets = 2.0 * p * q * f64::from(sample_count);
    1.0 - (het_count / expected_hets)
}

#[cfg(feature = "htsjdk-jni")]
pub mod germline {
    use crate::{
        genotype_utils::germline::{computeDiploidGenotypeCounts, sampleCount},
        instance_method::invoke,
        reference_types::{Failure, HtsResult},
    };
    use jni::{
        objects::{JObject, JString},
        JNIEnv,
    };
    use std::sync::atomic::{AtomicBool, Ordering};
    const MIN_SAMPLES: i32 = 10;
    static WARNED: AtomicBool = AtomicBool::new(false);
    fn warn(env: &mut JNIEnv, message: &str) -> HtsResult<()> {
        if !WARNED.load(Ordering::Relaxed) {
            crate::logging_utils::log(
                env,
                "org.broadinstitute.hellbender.tools.walkers.annotator.InbreedingCoeff",
                "warn",
                message,
            )?;
            WARNED.store(true, Ordering::Relaxed);
        }
        Ok(())
    }
    pub fn calculateIC(
        env: &mut JNIEnv,
        vc: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<(i32, f64)> {
        if invoke!(env, genotypes, "isEmpty", "()Z", &[])?.z()? {
            return Err(Failure(3,"java.lang.IllegalStateException: Must provide genotypes to calculate InbreedingCoeff".into()));
        }
        let t = computeDiploidGenotypeCounts(env, vc, genotypes, false)?;
        let n = sampleCount(env, genotypes, true)?;
        Ok((
            n,
            super::calculateIC(t.getRefs(), t.getHets(), t.getHoms(), n),
        ))
    }

    pub(crate) fn annotate<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<JObject<'j>> {
        if genotypes.is_null()
            || invoke!(env, genotypes, "size", "()I", &[])?.i()? < MIN_SAMPLES
            || !invoke!(env, vc, "isVariant", "()Z", &[])?.z()?
        {
            let contig =
                JString::from(invoke!(env, vc, "getContig", "()Ljava/lang/String;", &[])?.l()?);
            let contig: String = env.get_string(&contig)?.into();
            let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
            warn(env,&format!("InbreedingCoeff will not be calculated at position {contig}:{start} and possibly subsequent; at least {MIN_SAMPLES} samples must have called genotypes"))?;
            return Ok(crate::annotation_values::empty_map(env)?);
        }
        let (n, f) = calculateIC(env, vc, genotypes)?;
        if n < MIN_SAMPLES {
            warn(env,"InbreedingCoeff will not be calculated for at least one position; at least 10 samples must have called genotypes")?;
            return Ok(crate::annotation_values::empty_map(env)?);
        }
        crate::annotation_utils::formatDiploidResult(env, "InbreedingCoeff", f)
    }
}
