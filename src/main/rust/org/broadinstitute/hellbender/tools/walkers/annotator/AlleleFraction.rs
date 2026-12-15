//! Alternate allele fractions in GATK 4.7.0.0 AlleleFraction.annotate.
use crate::math_utils;

/// The caller owns this fresh conversion of the depth array. The reference entry
/// contributes to the denominator and is omitted from the emitted FORMAT/AF.
pub fn annotate(depths: &mut [f64]) -> bool {
    let sum = math_utils::sum(depths);
    if sum.is_nan() || sum < 0.0 {
        // The original MathUtils validation reports the sum using Java formatting.
        return false;
    }
    for alt in depths.iter_mut().skip(1) {
        *alt /= sum;
    }
    true
}

/// In GenotypeGVCFs, likelihoods are always null. A previously calculated
/// Bayesian AF takes precedence over a new estimate from AD.
#[allow(non_snake_case)]
pub(crate) fn annotateWithoutLikelihoods(
    env: &mut jni::JNIEnv,
    vc: &jni::objects::JObject,
    gt: &jni::objects::JObject,
    builder: &jni::objects::JObject,
) -> crate::reference_types::HtsResult<()> {
    use crate::{
        instance_method::invoke,
        reference_types::{Failure, HtsResult},
    };
    use jni::objects::{JIntArray, JString};
    if builder.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: gb is null".into(),
        ));
    }
    if vc.is_null() {
        return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: vc is null".into(),
        ));
    }
    env.with_local_frame(12, |env| -> HtsResult<()> {
        invoke!(
            env,
            vc,
            "getGenotypes",
            "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
            &[]
        )?;
        if gt.is_null() || !invoke!(env, gt, "isCalled", "()Z", &[])?.z()? {
            return Ok(());
        }
        let key = env.new_string("AF")?;
        if invoke!(
            env,
            gt,
            "hasExtendedAttribute",
            "(Ljava/lang/String;)Z",
            &[(&key).into()]
        )?
        .z()?
            || !invoke!(env, gt, "hasAD", "()Z", &[])?.z()?
        {
            return Ok(());
        }
        let ad = JIntArray::from(invoke!(env, gt, "getAD", "()[I", &[])?.l()?);
        let raw = crate::allele_subsetting_utils::int_values(env, &ad)?;
        let mut values = raw.into_iter().map(f64::from).collect::<Vec<_>>();
        if !annotate(&mut values) {
            let sum = math_utils::sum(&values);
            let sum = JString::from(
                env.call_static_method(
                    "java/lang/Double",
                    "toString",
                    "(D)Ljava/lang/String;",
                    &[sum.into()],
                )?
                .l()?,
            );
            let sum: String = env.get_string(&sum)?.into();
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Values in probability array sum to a negative number {sum}")));
        }
        // Arrays.copyOfRange(fractions, 1, fractions.length).
        let alts = values
            .get(1..)
            .ok_or_else(|| Failure(3, "java.lang.IllegalArgumentException: 1 > 0".into()))?;
        let out = env.new_double_array(alts.len() as i32)?;
        env.set_double_array_region(&out, 0, alts)?;
        invoke!(
            env,
            builder,
            "attribute",
            "(Ljava/lang/String;Ljava/lang/Object;)Lhtsjdk/variant/variantcontext/GenotypeBuilder;",
            &[(&key).into(), (&out).into()]
        )?;
        Ok(())
    })
}
