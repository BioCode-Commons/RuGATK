//! The two frequency calculations in AS_InbreedingCoeff.calculateIC.
#![allow(non_snake_case)]

pub enum AlleleCounts {
    Biallelic {
        ref_ac: f64,
        alt_ac: f64,
    },
    Multiallelic {
        alt_ac: f64,
        called_chromosomes: i32,
    },
}

pub fn calculateIC(counts: AlleleCounts, het_count: f64, sample_count: i32) -> f64 {
    let (ref_af, alt_af) = match counts {
        AlleleCounts::Biallelic { ref_ac, alt_ac } => {
            let ref_af = ref_ac / (alt_ac + ref_ac);
            (ref_af, 1.0 - ref_af)
        }
        AlleleCounts::Multiallelic {
            alt_ac,
            called_chromosomes,
        } => {
            let alt_af = alt_ac / f64::from(called_chromosomes);
            (1.0 - alt_af, alt_af)
        }
    };
    1.0 - (het_count / (2.0 * ref_af * alt_af * f64::from(sample_count)))
}

pub const MIN_SAMPLES: i32 = 10;

#[cfg(feature = "htsjdk-jni")]
pub mod germline {
    use super::{calculateIC, AlleleCounts, MIN_SAMPLES};
    use crate::{
        annotation_utils::encodeValueList,
        annotation_values::{empty_map, string_key},
        gatk_vcf_constants::AS_INBREEDING_COEFFICIENT_KEY,
        heterozygosity_calculator::germline::HeterozygosityCalculator,
        instance_method::invoke,
        reference_types::HtsResult,
    };
    use jni::{objects::JObject, JNIEnv};
    pub fn coefficients(env: &mut JNIEnv, vc: &JObject) -> HtsResult<Option<Vec<f64>>> {
        crate::utils::nonNull(vc)?;
        let counts = HeterozygosityCalculator::doGenotypeCalculations(env, vc)?;
        let samples = counts.getSampleCount();
        if samples < MIN_SAMPLES {
            return Ok(None);
        }
        let called = invoke!(env, vc, "getCalledChrCount", "()I", &[])?.i()?;
        let biallelic = invoke!(env, vc, "isBiallelic", "()Z", &[])?.z()?;
        let n = invoke!(env, vc, "getNAlleles", "()I", &[])?.i()?;
        let mut values = Vec::with_capacity((n - 1) as usize);
        for alt in 1..n as usize {
            let alt_ac = counts.getAlleleCount(alt);
            let c = if biallelic {
                AlleleCounts::Biallelic {
                    ref_ac: counts.getAlleleCount(0),
                    alt_ac,
                }
            } else {
                AlleleCounts::Multiallelic {
                    alt_ac,
                    called_chromosomes: called,
                }
            };
            values.push(calculateIC(c, counts.getHetCount(alt), samples));
        }
        Ok(Some(values))
    }
    pub fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
        env.with_local_frame_returning_local(10, |env| -> HtsResult<_> {
            let Some(values) = coefficients(env, vc)? else {
                return Ok(empty_map(env)?);
            };
            let key = string_key(env, AS_INBREEDING_COEFFICIENT_KEY)?;
            let result = encodeValueList(env, &values, "%.4f")?;
            Ok(env
                .call_static_method(
                    "java/util/Collections",
                    "singletonMap",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
                    &[(&key).into(), (&result).into()],
                )?
                .l()?)
        })
    }
}
