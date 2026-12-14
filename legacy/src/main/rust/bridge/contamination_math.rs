//! Primitive arrays crossing the original JDK, Commons Math and HTSJDK APIs.
use crate::reference_types::HtsResult;
use jni::{
    objects::{JDoubleArray, JIntArray, JObject, JObjectArray},
    JNIEnv,
};

pub(crate) const BINDINGS: &str = "org/rugatk/bindings/ContaminationBindings";
pub(crate) fn doubles<'j>(env: &JNIEnv<'j>, data: &[f64]) -> HtsResult<JDoubleArray<'j>> {
    let array = env.new_double_array(data.len() as i32)?;
    env.set_double_array_region(&array, 0, data)?;
    Ok(array)
}
pub(crate) fn ints<'j>(env: &JNIEnv<'j>, data: &[i32]) -> HtsResult<JIntArray<'j>> {
    let array = env.new_int_array(data.len() as i32)?;
    env.set_int_array_region(&array, 0, data)?;
    Ok(array)
}
pub(crate) fn read_doubles(env: &JNIEnv, array: JObject) -> HtsResult<Vec<f64>> {
    let array = JDoubleArray::from(array);
    let mut out = vec![0.; env.get_array_length(&array)? as usize];
    env.get_double_array_region(array, 0, &mut out)?;
    Ok(out)
}
pub(crate) fn read_ints(env: &JNIEnv, array: JObject) -> HtsResult<Vec<i32>> {
    let array = JIntArray::from(array);
    let mut out = vec![0; env.get_array_length(&array)? as usize];
    env.get_int_array_region(array, 0, &mut out)?;
    Ok(out)
}
pub(crate) fn strings<'j, 'a>(
    env: &mut JNIEnv<'j>,
    text: impl ExactSizeIterator<Item = &'a str>,
) -> HtsResult<JObjectArray<'j>> {
    let out = env.new_object_array(text.len() as i32, "java/lang/String", JObject::null())?;
    for (i, t) in text.enumerate() {
        let s = env.auto_local(env.new_string(t)?);
        env.set_object_array_element(&out, i as i32, s)?;
    }
    Ok(out)
}
pub(crate) fn transform(env: &mut JNIEnv, method: &str, values: &[f64]) -> HtsResult<Vec<f64>> {
    env.with_local_frame(8, |env| {
        let a = doubles(env, values)?;
        let x = env
            .call_static_method(BINDINGS, method, "([D)[D", &[(&a).into()])?
            .l()?;
        read_doubles(env, x)
    })
}
pub(crate) fn evaluate(
    env: &mut JNIEnv,
    stat: &str,
    argument: Option<f64>,
    values: &[f64],
) -> HtsResult<f64> {
    env.with_local_frame(8, |env| {
        let x = doubles(env, values)?;
        let object = match argument {
            Some(v) => env.new_object(stat, "(D)V", &[v.into()])?,
            None => env.new_object(stat, "()V", &[])?,
        };
        Ok(env
            .call_method(object, "evaluate", "([D)D", &[(&x).into()])?
            .d()?)
    })
}
/// Sequential DoubleStream.sum uses the JDK's compensated sum and infinity fallback.
pub(crate) fn stream_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    let (mut total, mut correction, mut simple) = (0.0, 0.0, 0.0);
    for value in values {
        let shifted = value - correction;
        let next = total + shifted;
        correction = (next - total) - shifted;
        total = next;
        simple += value;
    }
    let result = total - correction;
    if result.is_nan() && simple.is_infinite() {
        simple
    } else {
        result
    }
}

pub(crate) fn double_cmp(a: f64, b: f64) -> std::cmp::Ordering {
    let canonical = |x: f64| if x.is_nan() { f64::NAN } else { x };
    canonical(a).total_cmp(&canonical(b))
}
