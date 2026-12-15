//! Quality normalized by the depth of variant genotypes, as in GATK 4.7.0.0.
#![allow(non_snake_case)]

const MAX_QD_BEFORE_FIXING: f64 = 35.0;
const IDEAL_HIGH_QD: f64 = 30.0;
const JITTER_SIGMA: f64 = 3.0;

pub fn getKeyNames() -> &'static str {
    "QD"
}

/// The adapter evaluates virtual methods only on their original branch. The
/// installer lowers these predicates on JVM booleans at the named call sites.
pub struct Guards;
impl Guards {
    pub fn has_quality(has_log10_or_approx: bool) -> bool {
        has_log10_or_approx
    }
    pub fn has_genotypes(is_empty: bool) -> bool {
        !is_empty
    }
    pub fn read_raw_qual(has_log10: bool) -> bool {
        !has_log10
    }
    pub fn variant_genotype(is_het_or_homvar: bool) -> bool {
        is_het_or_homvar
    }
    pub fn no_ad(has_ad: bool) -> bool {
        !has_ad
    }
    pub fn no_dp(has_dp: bool) -> bool {
        !has_dp
    }
}

pub fn phred_qual(log10_error: f64) -> f64 {
    -10.0 * log10_error
}
pub fn annotate(qual: f64, depth: i32) -> f64 {
    qual / f64::from(depth)
}

/// `None` requests one nextGaussian() on Utils.getRandomGenerator(). NaN
/// takes that path as in Java. The ordinary branch preserves negative zero.
pub fn fixTooHighQD(qd: f64) -> Option<f64> {
    if qd < MAX_QD_BEFORE_FIXING {
        Some(qd)
    } else {
        None
    }
}

pub fn fix_with_gaussian(gaussian: f64) -> f64 {
    IDEAL_HIGH_QD + gaussian * JITTER_SIGMA
}

#[derive(Clone, Copy)]
pub struct Depth {
    pub total: i32,
    pub ad_restricted: i32,
}

impl Depth {
    /// MathUtils.sum returns a long. GATK narrows it to int before entering
    /// this branch and uses Java int arithmetic for both accumulators.
    pub fn with_ad(self, total_ad: i32, ref_ad: i32) -> Self {
        Self {
            total: self.total.wrapping_add(total_ad),
            ad_restricted: if total_ad.wrapping_sub(ref_ad) > 1 {
                self.ad_restricted.wrapping_add(total_ad)
            } else {
                self.ad_restricted
            },
        }
    }

    pub fn with_fallback(total: i32, evidence_or_dp: i32) -> i32 {
        total.wrapping_add(evidence_or_dp)
    }

    pub fn getDepth(self) -> i32 {
        if self.ad_restricted > 0 {
            self.ad_restricted
        } else {
            self.total
        }
    }
}

/// GenotypeGVCFs does not supply read likelihoods. For AD absent or all
/// zero the original getDepth therefore falls back directly to DP.
#[cfg(feature = "htsjdk-jni")]
pub mod germline {
    use super::Depth;
    use crate::{
        gatk_vcf_constants::RAW_QUAL_APPROX_KEY,
        instance_method::invoke,
        reference_types::{text, Failure, HtsResult},
    };
    use jni::{
        errors::Error,
        objects::{JIntArray, JObject},
        JNIEnv,
    };

    pub fn getDepth(env: &mut JNIEnv, genotypes: &JObject) -> HtsResult<i32> {
        getDepthWithEvidence(env, genotypes, |_, _| Ok(None))
    }

    /// Return Some(sampleEvidenceCount) when likelihoods are available, even
    /// for a count of zero. None selects the original no-likelihoods DP path.
    pub fn getDepthWithEvidence(
        env: &mut JNIEnv,
        genotypes: &JObject,
        mut evidence: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<i32>>,
    ) -> HtsResult<i32> {
        let mut depth = Depth {
            total: 0,
            ad_restricted: 0,
        };
        let mut values = Vec::new();
        let it = invoke!(env, genotypes, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
        let it = env.auto_local(it);
        while invoke!(env, &*it, "hasNext", "()Z", &[])?.z()? {
            let g = invoke!(env, &*it, "next", "()Ljava/lang/Object;", &[])?.l()?;
            let g = env.auto_local(g);
            if !invoke!(env, &*g, "isHet", "()Z", &[])?.z()?
                && !invoke!(env, &*g, "isHomVar", "()Z", &[])?.z()?
            {
                continue;
            }
            if invoke!(env, &*g, "hasAD", "()Z", &[])?.z()? {
                let ad = JIntArray::from(invoke!(env, &*g, "getAD", "()[I", &[])?.l()?);
                let ad = env.auto_local(ad);
                values.resize(env.get_array_length(&*ad)? as usize, 0);
                env.get_int_array_region(&*ad, 0, &mut values)?;
                let total = crate::math_utils::sum_ints(&values) as i32;
                if total != 0 {
                    depth = depth.with_ad(total, values[0]);
                    continue;
                }
            }
            if let Some(count) = evidence(env, &g)? {
                depth.total = Depth::with_fallback(depth.total, count);
            } else if invoke!(env, &*g, "hasDP", "()Z", &[])?.z()? {
                depth.total =
                    Depth::with_fallback(depth.total, invoke!(env, &*g, "getDP", "()I", &[])?.i()?);
            }
        }
        Ok(depth.getDepth())
    }

    pub fn fixTooHighQD(env: &mut JNIEnv, qd: f64) -> HtsResult<f64> {
        if let Some(value) = super::fixTooHighQD(qd) {
            return Ok(value);
        }
        let random = crate::utils::getRandomGenerator(env)?;
        Ok(super::fix_with_gaussian(
            invoke!(env, random, "nextGaussian", "()D", &[])?.d()?,
        ))
    }

    fn readRawQual(env: &mut JNIEnv, vc: &JObject, key: &JObject) -> HtsResult<f64> {
        match invoke!(
            env,
            vc,
            "getAttributeAsInt",
            "(Ljava/lang/String;I)I",
            &[key.into(), 0.into()]
        ) {
            Ok(v) => Ok(f64::from(v.i()?)),
            Err(Error::JavaException) => {
                let e = env.exception_occurred()?;
                env.exception_clear()?;
                if !env.is_instance_of(&e, "java/lang/NumberFormatException")? {
                    env.throw(e)?;
                    return Err(Error::JavaException.into());
                }
                let contig = text(env, vc, "getContig")?;
                let start = invoke!(env, vc, "getStart", "()I", &[])?.i()?;
                let msg = text(env, &e, "getMessage")?;
                Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Error at: {contig}:{start} when parsing {RAW_QUAL_APPROX_KEY}: {msg}")))
            }
            Err(e) => Err(e.into()),
        }
    }

    pub fn annotate<'j>(env: &mut JNIEnv<'j>, vc: &JObject) -> HtsResult<JObject<'j>> {
        annotateWithEvidence(env, vc, |_, _| Ok(None))
    }

    /// Call during makeAnnotatedCall, before advancing to the next assembly
    /// region. High QD consumes the same RNG as positional downsampling.
    pub fn annotateWithEvidence<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        evidence: impl FnMut(&mut JNIEnv, &JObject) -> HtsResult<Option<i32>>,
    ) -> HtsResult<JObject<'j>> {
        crate::utils::nonNull(vc)?;
        env.with_local_frame_returning_local(16, |env| {
            let key = if invoke!(env, vc, "hasLog10PError", "()Z", &[])?.z()? {
                None
            } else {
                let key = crate::annotation_values::string_key(env, RAW_QUAL_APPROX_KEY)?;
                if !invoke!(
                    env,
                    vc,
                    "hasAttribute",
                    "(Ljava/lang/String;)Z",
                    &[(&key).into()]
                )?
                .z()?
                {
                    return Ok(crate::annotation_values::empty_map(env)?);
                }
                Some(key)
            };
            let gs = invoke!(
                env,
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[]
            )?
            .l()?;
            if gs.is_null() || invoke!(env, &gs, "isEmpty", "()Z", &[])?.z()? {
                return Ok(crate::annotation_values::empty_map(env)?);
            }
            let depth = getDepthWithEvidence(env, &gs, evidence)?;
            if depth == 0 {
                return Ok(crate::annotation_values::empty_map(env)?);
            }
            let qual = if let Some(key) = key {
                readRawQual(env, vc, &key)?
            } else {
                super::phred_qual(invoke!(env, vc, "getLog10PError", "()D", &[])?.d()?)
            };
            let qd = fixTooHighQD(env, super::annotate(qual, depth))?;
            crate::annotation_utils::formatInfoResult(env, super::getKeyNames(), qd, "%.2f")
        })
    }
}
