//! Shared tranche fields and rendering used by GatherTranches.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::variant_recalibrator_argument_collection::Mode;
#[cfg(feature = "htsjdk-jni")]
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};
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
#[cfg(feature = "htsjdk-jni")]
#[derive(Clone, Copy)]
enum Argument<'a> {
    Double(f64),
    Long(i64),
    Integer(i32),
    Text(&'a str),
}
#[cfg(feature = "htsjdk-jni")]
fn formatJava(env: &mut JNIEnv, fmt: &str, values: &[Argument]) -> HtsResult<String> {
    let args = env.new_object_array(values.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, v) in values.iter().enumerate() {
        let obj = match v {
            Argument::Double(v) => env
                .call_static_method(
                    "java/lang/Double",
                    "valueOf",
                    "(D)Ljava/lang/Double;",
                    &[(*v).into()],
                )?
                .l()?,
            Argument::Long(v) => env
                .call_static_method(
                    "java/lang/Long",
                    "valueOf",
                    "(J)Ljava/lang/Long;",
                    &[(*v).into()],
                )?
                .l()?,
            Argument::Integer(v) => env
                .call_static_method(
                    "java/lang/Integer",
                    "valueOf",
                    "(I)Ljava/lang/Integer;",
                    &[(*v).into()],
                )?
                .l()?,
            Argument::Text(v) => env.new_string(v)?.into(),
        };
        env.set_object_array_element(&args, i as i32, &obj)?;
        env.delete_local_ref(obj)?;
    }
    let fmt = env.new_string(fmt)?;
    let s = JString::from(
        env.call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&args).into()],
        )?
        .l()?,
    );
    let s: String = env.get_string(&s)?.into();
    Ok(s)
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn tranchesString(
    env: &mut JNIEnv,
    rows: &mut [crate::truth_sensitivity_tranche::TruthSensitivityTranche],
    model: Mode,
) -> HtsResult<String> {
    rows.sort_by_key(|x| x.data.callsAtTruthSites);
    let mut text = String::new();
    let mut prev = 0.0;
    for row in rows {
        let index = row.getTrancheIndex();
        let value = row.data.getTrancheString(env, index, prev, model)?;
        text.push_str(&value);
        prev = index;
    }
    Ok(text)
}

#[cfg(feature = "htsjdk-jni")]
impl Tranche {
    fn getTrancheString(
        &self,
        env: &mut JNIEnv,
        index: f64,
        prev: f64,
        model: Mode,
    ) -> HtsResult<String> {
        use Argument::*;
        env.with_local_frame(18, |env| {
            formatJava(
                env,
                "%.2f,%d,%d,%.4f,%.4f,%.4f,VQSRTranche%s%.2fto%.2f,%s,%d,%d,%.4f%n",
                &[
                    Double(index),
                    Long(self.numKnown),
                    Long(self.numNovel),
                    Double(self.knownTiTv),
                    Double(self.novelTiTv),
                    Double(self.minVQSLod),
                    Text(model.name()),
                    Double(prev),
                    Double(index),
                    Text(model.name()),
                    Integer(self.accessibleTruthSites),
                    Integer(self.callsAtTruthSites),
                    Double(self.getTruthSensitivity()),
                ],
            )
        })
    }
}
fn bad(msg: String) -> Failure {
    Failure(2, format!("Unknown file is malformed: {msg}"))
}
pub(crate) type Bindings<'a> = std::collections::HashMap<&'a str, &'a str>;
#[cfg(feature = "jvm-free")]
#[path = "Tranche/native.rs"]
pub(crate) mod native;
fn field<'a>(m: &Bindings<'a>, key: &str, default: Option<&'a str>) -> HtsResult<&'a str> {
    m.get(key).copied().or(default).ok_or_else(|| {
        bad(format!(
            "Malformed tranches file.  Missing required key {key}"
        ))
    })
}
#[cfg(feature = "htsjdk-jni")]
fn numeric<T>(
    env: &mut JNIEnv,
    key: &str,
    value: &str,
    f: impl FnOnce(&mut JNIEnv, &JString) -> jni::errors::Result<T>,
) -> HtsResult<T> {
    let s = env.new_string(value)?;
    match f(env, &s) {
        Ok(v) => Ok(v),
        Err(e) => {
            if crate::reference_types::exception_if(env, "java/lang/NumberFormatException")?
                .is_some()
            {
                Err(bad(format!(
                    "Malformed tranches file. Invalid value for key {key}"
                )))
            } else {
                Err(e.into())
            }
        }
    }
}
#[cfg(feature = "htsjdk-jni")]
fn fieldError(
    bindings: &Bindings,
    e: Failure,
    k: &str,
    method: &'static str,
    invalid: i32,
    missing: i32,
    read: i32,
) -> Failure {
    let no_key = !bindings.contains_key(k);
    crate::vqslod_tranche::inputFailureWithFrames(
        e,
        "org.broadinstitute.hellbender.exceptions.UserException$MalformedFile",
        read,
        &[crate::java_stack_trace::Site::new(
            "org.broadinstitute.hellbender.tools.walkers.vqsr.Tranche",
            method,
            "Tranche.java",
            if no_key { missing } else { invalid },
        )],
    )
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getRequiredDouble(
    env: &mut JNIEnv,
    bindings: &Bindings,
    k: &str,
    read: i32,
) -> HtsResult<f64> {
    let result = field(bindings, k, None).and_then(|value| {
        numeric(env, k, value, |e, s| {
            e.call_static_method(
                "java/lang/Double",
                "parseDouble",
                "(Ljava/lang/String;)D",
                &[s.into()],
            )?
            .d()
        })
    });
    result.map_err(|e| fieldError(bindings, e, k, "getRequiredDouble", 165, 168, read))
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getOptionalDouble(
    env: &mut JNIEnv,
    bindings: &Bindings,
    k: &str,
    default: &str,
    read: i32,
) -> HtsResult<f64> {
    let result = field(bindings, k, Some(default)).and_then(|value| {
        numeric(env, k, value, |e, s| {
            e.call_static_method(
                "java/lang/Double",
                "parseDouble",
                "(Ljava/lang/String;)D",
                &[s.into()],
            )?
            .d()
        })
    });
    result.map_err(|e| fieldError(bindings, e, k, "getOptionalDouble", 176, 176, read))
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getRequiredLong(
    env: &mut JNIEnv,
    bindings: &Bindings,
    k: &str,
    read: i32,
) -> HtsResult<i64> {
    let result = field(bindings, k, None).and_then(|value| {
        numeric(env, k, value, |e, s| {
            e.call_static_method(
                "java/lang/Long",
                "parseLong",
                "(Ljava/lang/String;)J",
                &[s.into()],
            )?
            .j()
        })
    });
    result.map_err(|e| fieldError(bindings, e, k, "getRequiredLong", 205, 208, read))
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getOptionalLong(
    env: &mut JNIEnv,
    bindings: &Bindings,
    k: &str,
    default: &str,
    read: i32,
) -> HtsResult<i64> {
    let result = field(bindings, k, Some(default)).and_then(|value| {
        numeric(env, k, value, |e, s| {
            e.call_static_method(
                "java/lang/Long",
                "parseLong",
                "(Ljava/lang/String;)J",
                &[s.into()],
            )?
            .j()
        })
    });
    result.map_err(|e| fieldError(bindings, e, k, "getOptionalLong", 216, 216, read))
}
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getOptionalInteger(
    env: &mut JNIEnv,
    bindings: &Bindings,
    k: &str,
    default: &str,
    read: i32,
) -> HtsResult<i32> {
    let result = field(bindings, k, Some(default)).and_then(|value| {
        numeric(env, k, value, |e, s| {
            e.call_static_method(
                "java/lang/Integer",
                "parseInt",
                "(Ljava/lang/String;)I",
                &[s.into()],
            )?
            .i()
        })
    });
    result.map_err(|e| fieldError(bindings, e, k, "getOptionalInteger", 196, 196, read))
}
