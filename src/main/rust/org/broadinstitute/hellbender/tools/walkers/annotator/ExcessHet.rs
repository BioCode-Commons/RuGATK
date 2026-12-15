//! GATK 4.7.0.0 exact right-tailed test of excess heterozygosity.
#![allow(non_snake_case)]
use jni::{
    errors::{Error, Result},
    objects::{JObject, ReleaseMode},
    JNIEnv,
};
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.annotator.ExcessHet";
const CLASS: &str = "org/broadinstitute/hellbender/tools/walkers/annotator/ExcessHet";
const PAIR: &str = "org/apache/commons/lang3/tuple/Pair";
const MIN_NEEDED_VALUE: f64 = 1.0e-16;

fn at<'j, T>(
    env: &mut JNIEnv<'j>,
    name: &'static str,
    entry: &str,
    line: i32,
    run: impl FnOnce(&mut JNIEnv<'j>) -> Result<T>,
) -> Result<T> {
    let result = run(env);
    if matches!(result, Err(Error::JavaException)) {
        crate::annotation_trace::restore(env, OWNER, name, entry, false, |_| {
            vec![crate::java_stack_trace::Site::new(
                OWNER,
                name,
                "ExcessHet.java",
                line,
            )]
        });
    }
    result
}

fn bounds<T>(env: &mut JNIEnv, index: i32, len: i32) -> Result<T> {
    env.throw_new(
        "java/lang/ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {len}"),
    )?;
    Err(Error::JavaException)
}

/// Right-tail probability before GATK's two final JDK bounds.
pub fn right_probability(
    env: &mut JNIEnv,
    het: i32,
    reference: i32,
    alternate: i32,
) -> Result<f64> {
    for (count, message, line) in [
        (het, "Het count cannot be less than 0", 138),
        (reference, "Ref count cannot be less than 0", 139),
        (alternate, "Hom count cannot be less than 0", 140),
    ] {
        if count < 0 {
            return at(env, "exactTest", "excessExact", line, |env| {
                let message = env.new_string(message)?;
                env.call_static_method(
                    "org/broadinstitute/hellbender/utils/Utils",
                    "validateArg",
                    "(ZLjava/lang/String;)V",
                    &[false.into(), (&message).into()],
                )?;
                unreachable!("GATK validateArg(false, message) always throws")
            });
        }
    }
    let rare = 2i32
        .wrapping_mul(reference.min(alternate))
        .wrapping_add(het);
    let n = het.wrapping_add(reference).wrapping_add(alternate);
    let len = rare.wrapping_add(1);
    let probs = at(env, "exactTest", "excessExact", 156, |env| {
        env.new_double_array(len)
    })?;
    // A checked allocation still happens before this case, as in GATK. For
    // zero rare copies and zero observed heterozygotes, mid is always zero,
    // both loops are empty and the denominator is 1.0. Keep the actual JVM
    // array contents, without acquiring and copying an elements buffer.
    if rare == 0 && het == 0 {
        env.set_double_array_region(&probs, 0, &[1.0])?;
        return Ok(1.0);
    }
    let twice_n = 2.0 * f64::from(n);
    let mut mid = (f64::from(rare) * (twice_n - f64::from(rare)) / (twice_n - 1.0)).floor() as i32;
    if mid % 2 != rare % 2 {
        mid = mid.wrapping_add(1);
    }
    if !(0..len).contains(&mid) {
        return at(env, "exactTest", "excessExact", 164, |env| {
            bounds(env, mid, len)
        });
    }
    let mut sum = 1.0;
    let right = {
        // Keep the JVM allocation and its failure semantics. The array is newly
        // allocated here, and no other JVM or native thread has a reference to it.
        let mut p = unsafe { env.get_array_elements(&probs, ReleaseMode::CopyBack)? };
        p[mid as usize] = 1.0;
        let mut h = mid;
        let mut r = rare.wrapping_sub(mid) / 2;
        let mut c = n.wrapping_sub(h).wrapping_sub(r);
        while h >= 2 {
            let next = p[h as usize] * f64::from(h) * (f64::from(h) - 1.0)
                / (4.0 * (f64::from(r) + 1.0) * (f64::from(c) + 1.0));
            if next < MIN_NEEDED_VALUE {
                break;
            }
            h -= 2;
            p[h as usize] = next;
            sum += next;
            r = r.wrapping_add(1);
            c = c.wrapping_add(1);
        }
        h = mid;
        r = rare.wrapping_sub(mid) / 2;
        c = n.wrapping_sub(h).wrapping_sub(r);
        while h <= rare.wrapping_sub(2) {
            let next = p[h as usize] * 4.0 * f64::from(r) * f64::from(c)
                / ((f64::from(h) + 2.0) * (f64::from(h) + 1.0));
            if next < MIN_NEEDED_VALUE {
                break;
            }
            h += 2;
            p[h as usize] = next;
            sum += next;
            r = r.wrapping_sub(1);
            c = c.wrapping_sub(1);
        }
        p.get(het as usize).map(|v| v / sum)
    };
    let Some(right) = right else {
        return at(env, "exactTest", "excessExact", 207, |env| {
            bounds(env, het, len)
        });
    };
    let right = if rare == het {
        right
    } else {
        let suffix = env
            .call_static_method(
                "java/util/Arrays",
                "copyOfRange",
                "([DII)[D",
                &[(&probs).into(), het.wrapping_add(1).into(), len.into()],
            )?
            .l()?;
        let total = env
            .call_static_method(
                "org/apache/commons/math3/stat/StatUtils",
                "sum",
                "([D)D",
                &[(&suffix).into()],
            )?
            .d()?;
        right + total / sum
    };
    Ok(right)
}

/// Public Rust callers keep the bounded return value. The Java entry point
/// invokes these same two JDK methods directly at its declared call sites.
pub fn exactTest(env: &mut JNIEnv, het: i32, reference: i32, alternate: i32) -> Result<f64> {
    let right = right_probability(env, het, reference, alternate)?;
    let limited = env
        .call_static_method(
            "java/lang/Math",
            "min",
            "(DD)D",
            &[1_f64.into(), right.into()],
        )?
        .d()?;
    env.call_static_method(
        "java/lang/Math",
        "max",
        "(DD)D",
        &[0_f64.into(), limited.into()],
    )?
    .d()
}

/// Narrow each genotype count as Java double-to-int before the exact test.
pub fn genotype_count(count: f64) -> i32 {
    count as i32
}

/// The stream counts all eligible genotypes before Java narrows long to int.
pub fn sample_count(from_stream: i64) -> i32 {
    from_stream as i32
}
pub const ROUND_GENOTYPE_COUNTS: bool = true;

pub fn use_phred_limit(p_value: f64) -> bool {
    p_value < 1.0e-59
}

/// Math.log10 is supplied by the original JDK. The explicit addition makes
/// the log10(1) case positive zero, matching GATK's expression exactly.
pub fn phred_score(log10_p: f64) -> f64 {
    -10.0 * log10_p + 0.0
}

/// The Java-facing adapter only obtains virtual results and invokes the
/// declared HTSJDK, Pair and JDK methods in their original caller frame.
pub fn has_samples(sample_count: i32) -> bool {
    sample_count >= 1
}

pub fn annotation_key() -> &'static str {
    "ExcessHet"
}
pub fn format_pattern() -> &'static str {
    "%.4f"
}

/// The installer specializes the two possible boolean inputs so these
/// short-circuit decisions do not require a JNI call for every getter.
pub fn founders_absent(has_genotypes: bool) -> bool {
    !has_genotypes
}
pub fn founders_empty(is_empty: bool) -> bool {
    is_empty
}
pub fn calculate_for_variant(is_variant: bool) -> bool {
    is_variant
}

pub fn annotateRawData<'j>() -> JObject<'j> {
    JObject::null()
}
pub fn combineRawData<'j>() -> JObject<'j> {
    JObject::null()
}

pub fn calculateEH<'j>(
    env: &mut JNIEnv<'j>,
    refs: f64,
    hets: f64,
    homs: f64,
    n: i32,
) -> Result<JObject<'j>> {
    let r = genotype_count(refs);
    let h = genotype_count(hets);
    let a = genotype_count(homs);
    let p = at(env, "calculateEH", "excessScore", 109, |env| {
        env.call_static_method(
            CLASS,
            "exactTest",
            "(III)D",
            &[h.into(), r.into(), a.into()],
        )?
        .d()
    })?;
    let score = if use_phred_limit(p) {
        env.get_static_field(CLASS, "PHRED_SCALED_MIN_P_VALUE", "D")?
            .d()?
    } else {
        phred_score(
            env.call_static_method("java/lang/Math", "log10", "(D)D", &[p.into()])?
                .d()?,
        )
    };
    let samples = env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[n.into()],
        )?
        .l()?;
    let score = env
        .call_static_method(
            "java/lang/Double",
            "valueOf",
            "(D)Ljava/lang/Double;",
            &[score.into()],
        )?
        .l()?;
    env.call_static_method(
        PAIR,
        "of",
        "(Ljava/lang/Object;Ljava/lang/Object;)Lorg/apache/commons/lang3/tuple/Pair;",
        &[(&samples).into(), (&score).into()],
    )?
    .l()
}

pub fn annotate<'j>(env: &mut JNIEnv<'j>, this: &JObject, vc: &JObject) -> Result<JObject<'j>> {
    let genotypes = at(env, "annotate", "excessAnnotate", 80, |env| {
        env.call_method(this,"getFounderGenotypes","(Lhtsjdk/variant/variantcontext/VariantContext;)Lhtsjdk/variant/variantcontext/GenotypesContext;",&[vc.into()])?.l()
    })?;
    if founders_absent(!genotypes.is_null())
        || founders_empty(at(env, "annotate", "excessAnnotate", 81, |env| {
            env.call_method(&genotypes, "isEmpty", "()Z", &[])?.z()
        })?)
        || !calculate_for_variant(at(env, "annotate", "excessAnnotate", 81, |env| {
            env.call_method(vc, "isVariant", "()Z", &[])?.z()
        })?)
    {
        return crate::annotation_values::empty_map(env);
    }
    let pair = at(env, "annotate", "excessAnnotate", 84, |env| {
        env.call_static_method(CLASS,"calculateEH","(Lhtsjdk/variant/variantcontext/VariantContext;Lhtsjdk/variant/variantcontext/GenotypesContext;)Lorg/apache/commons/lang3/tuple/Pair;",&[vc.into(),(&genotypes).into()])?.l()
    })?;
    format_result(env, this, &pair)
}

fn format_result<'j>(env: &mut JNIEnv<'j>, this: &JObject, pair: &JObject) -> Result<JObject<'j>> {
    let count = env
        .call_method(pair, "getLeft", "()Ljava/lang/Object;", &[])?
        .l()?;
    let n = env.call_method(&count, "intValue", "()I", &[])?.i()?;
    let value = env
        .call_method(pair, "getRight", "()Ljava/lang/Object;", &[])?
        .l()?;
    if !has_samples(n) {
        return crate::annotation_values::empty_map(env);
    }
    let keys = env
        .call_method(this, "getKeyNames", "()Ljava/util/List;", &[])?
        .l()?;
    let key = crate::annotation_trace::element(env, &keys, 0)?;
    let fmt = env.new_string(format_pattern())?;
    let args = env.new_object_array(1, "java/lang/Object", &value)?;
    let formatted = env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&args).into()],
        )?
        .l()?;
    env.call_static_method(
        "java/util/Collections",
        "singletonMap",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/util/Map;",
        &[(&key).into(), (&formatted).into()],
    )?
    .l()
}

pub fn getKeyNames<'j>(env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
    let key = crate::annotation_values::string_key(env, annotation_key())?;
    env.call_static_method(
        "java/util/Collections",
        "singletonList",
        "(Ljava/lang/Object;)Ljava/util/List;",
        &[(&key).into()],
    )?
    .l()
}
/// The compiler-generated predicate is the original reference to
/// GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ.
pub fn diploidCounts<'j>(
    env: &mut JNIEnv<'j>,
    vc: &JObject,
    genotypes: &JObject,
) -> Result<JObject<'j>> {
    at(env, "calculateEH", "excessDiploidCounts", 96, |env| {
        env.call_static_method("org/broadinstitute/hellbender/utils/GenotypeUtils","computeDiploidGenotypeCounts","(Lhtsjdk/variant/variantcontext/VariantContext;Lhtsjdk/variant/variantcontext/GenotypesContext;Z)Lorg/broadinstitute/hellbender/utils/GenotypeCounts;",&[vc.into(),genotypes.into(),ROUND_GENOTYPE_COUNTS.into()])?.l()
    })
}

pub fn calculateEHFromGenotypes<'j>(
    env: &mut JNIEnv<'j>,
    stream: &JObject,
    predicate: &JObject,
    counts: &JObject,
) -> Result<JObject<'j>> {
    let n = sample_count(at(env, "calculateEH", "excessFromGenotypes", 98, |env| {
        let filtered = env
            .call_method(
                stream,
                "filter",
                "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
                &[predicate.into()],
            )?
            .l()?;
        env.call_method(&filtered, "count", "()J", &[])?.j()
    })?);
    at(env, "calculateEH", "excessFromGenotypes", 100, |env| {
        env.call_static_method(CLASS,"calculateEH","(Lorg/broadinstitute/hellbender/utils/GenotypeCounts;I)Lorg/apache/commons/lang3/tuple/Pair;",&[counts.into(),n.into()])?.l()
    })
}

/// GenotypeGVCFs operates directly on HTSJDK founder genotypes.
pub mod germline {
    use super::{JNIEnv, JObject};
    use crate::{
        genotype_utils::germline::{computeDiploidGenotypeCounts, sampleCount},
        instance_method::invoke,
        reference_types::HtsResult,
    };

    pub fn calculateEH(
        env: &mut JNIEnv,
        vc: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<(i32, f64)> {
        let t = computeDiploidGenotypeCounts(env, vc, genotypes, super::ROUND_GENOTYPE_COUNTS)?;
        let n = sampleCount(env, genotypes, false)?;
        let p = super::exactTest(
            env,
            t.getHets() as i32,
            t.getRefs() as i32,
            t.getHoms() as i32,
        )?;
        let score = if super::use_phred_limit(p) {
            -10.0 * crate::natural_log_utils::unary(env, "log10", super::MIN_NEEDED_VALUE)?
        } else {
            super::phred_score(crate::natural_log_utils::unary(env, "log10", p)?)
        };
        Ok((n, score))
    }

    pub(crate) fn annotate<'j>(
        env: &mut JNIEnv<'j>,
        vc: &JObject,
        genotypes: &JObject,
    ) -> HtsResult<JObject<'j>> {
        if genotypes.is_null()
            || invoke!(env, genotypes, "isEmpty", "()Z", &[])?.z()?
            || !invoke!(env, vc, "isVariant", "()Z", &[])?.z()?
        {
            return Ok(crate::annotation_values::empty_map(env)?);
        }
        let (n, score) = calculateEH(env, vc, genotypes)?;
        if !super::has_samples(n) {
            return Ok(crate::annotation_values::empty_map(env)?);
        }
        crate::annotation_utils::formatDiploidResult(env, super::annotation_key(), score)
    }
}
