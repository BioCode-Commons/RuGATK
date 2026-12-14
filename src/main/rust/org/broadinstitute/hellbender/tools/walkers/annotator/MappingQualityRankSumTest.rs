//! Mapping-quality measurements supplied to the reference/alternate read rank-sum test.
#![allow(non_snake_case)]
use crate::{
    annotation_values::string_key,
    gatk_vcf_constants::MAP_QUAL_RANK_SUM_KEY,
    java_stack_trace::{visit_pending, Site},
    reference_types::{text, HtsResult},
};
use jni::{
    errors::{Error, Result},
    objects::{JObject, JObjectArray},
    JNIEnv,
};

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.annotator.MappingQualityRankSumTest";
fn site(line: i32) -> Site {
    Site::new(
        OWNER,
        "getElementForRead",
        "MappingQualityRankSumTest.java",
        line,
    )
}

pub fn getKeyNames<'j>(env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
    let key = string_key(env, MAP_QUAL_RANK_SUM_KEY)?;
    env.call_static_method(
        "java/util/Collections",
        "singletonList",
        "(Ljava/lang/Object;)Ljava/util/List;",
        &[(&key).into()],
    )?
    .l()
}

pub fn getElementForRead<'j>(
    env: &mut JNIEnv<'j>,
    read: &JObject,
    _variant: &JObject,
) -> Result<JObject<'j>> {
    if read.is_null() {
        env.throw_new(
            "java/lang/IllegalArgumentException",
            "Null object is not allowed here.",
        )?;
        restore_site(
            env,
            &[
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    643,
                ),
                Site::new(
                    "org.broadinstitute.hellbender.utils.Utils",
                    "nonNull",
                    "Utils.java",
                    631,
                ),
                site(41),
            ],
        );
        return Err(Error::JavaException);
    }
    // GATKRead supplies an abstract int getter. Retain dispatch to the caller's actual read.
    let value = env
        .call_method(read, "getMappingQuality", "()I", &[])
        .and_then(|v| v.i());
    let result = value.and_then(|mq| {
        env.call_static_method(
            "java/util/OptionalDouble",
            "of",
            "(D)Ljava/util/OptionalDouble;",
            &[f64::from(mq).into()],
        )?
        .l()
    });
    if result.is_err() {
        restore_site(env, &[site(42)]);
    }
    result
}

// Replace the single pair of forwarding frames, retaining the original exception and causes.
fn restore_site(env: &mut JNIEnv, replacement: &[Site]) {
    let Ok(primary) = env.exception_occurred() else {
        return;
    };
    if primary.is_null() {
        return;
    }
    let result = visit_pending(env, |e, t| {
        let trace = JObjectArray::from(
            e.call_method(t, "getStackTrace", "()[Ljava/lang/StackTraceElement;", &[])?
                .l()?,
        );
        let count = e.get_array_length(&trace)?;
        for i in 0..count - 1 {
            let matches = e.with_local_frame(12, |e| -> HtsResult<bool> {
                let native = e.get_object_array_element(&trace, i)?;
                let caller = e.get_object_array_element(&trace, i + 1)?;
                Ok(text(e, &native, "getClassName")?
                    == "org.broadinstitute.hellbender.rust.Annotations"
                    && text(e, &native, "getMethodName")? == "mappingQualityRankSumElement"
                    && text(e, &caller, "getClassName")? == OWNER
                    && text(e, &caller, "getMethodName")? == "getElementForRead")
            })?;
            if !matches {
                continue;
            }
            let delta = replacement.len() as i32 - 2;
            let out = e.new_object_array(
                count + delta,
                "java/lang/StackTraceElement",
                JObject::null(),
            )?;
            for j in 0..count + delta {
                e.with_local_frame(12, |e| -> HtsResult<()> {
                    let value = if j >= i && j < i + replacement.len() as i32 {
                        replacement[(j - i) as usize].element(e)?
                    } else {
                        e.get_object_array_element(&trace, if j < i { j } else { j - delta })?
                    };
                    e.set_object_array_element(&out, j, value)?;
                    Ok(())
                })?;
            }
            e.call_method(
                t,
                "setStackTrace",
                "([Ljava/lang/StackTraceElement;)V",
                &[(&out).into()],
            )?;
            break;
        }
        Ok(())
    });
    if result.is_err() {
        let _ = env.exception_clear();
        let _ = env.throw(primary);
    }
}
