//! Preserve the JVM exception object, its causal graph and its original bounded caller trace.
use jni::{
    errors::Result,
    objects::{GlobalRef, JObject, JObjectArray, JString},
    JNIEnv,
};
const ELEMENT: &str = "java/lang/StackTraceElement";
const TRACE: &str = "()[Ljava/lang/StackTraceElement;";

fn text(e: &mut JNIEnv, obj: &JObject, name: &str) -> Result<String> {
    let value = JString::from(e.call_method(obj, name, "()Ljava/lang/String;", &[])?.l()?);
    let text = e.get_string(&value)?.into();
    Ok(text)
}
fn bridge(e: &mut JNIEnv, frame: &JObject, method: &str) -> Result<bool> {
    Ok(
        text(e, frame, "getClassName")? == "org.broadinstitute.hellbender.rust.Bqsr"
            && text(e, frame, "getMethodName")? == method,
    )
}
fn fix_one(e: &mut JNIEnv, obj: &JObject, method: &str, tail: &[GlobalRef]) -> Result<()> {
    let frames = JObjectArray::from(e.call_method(obj, "getStackTrace", TRACE, &[])?.l()?);
    let n = e.get_array_length(&frames)?;
    for i in 0..n {
        let f = e.get_object_array_element(&frames, i)?;
        let matched = bridge(e, &f, method)?;
        e.delete_local_ref(f)?;
        if !matched {
            continue;
        }
        let len = n.min(i + tail.len() as i32);
        let dest = e.new_object_array(len, ELEMENT, JObject::null())?;
        for j in 0..i {
            let f = e.get_object_array_element(&frames, j)?;
            e.set_object_array_element(&dest, j, &f)?;
            e.delete_local_ref(f)?;
        }
        for j in i..len {
            e.set_object_array_element(&dest, j, &tail[(j - i) as usize])?;
        }
        e.call_method(
            obj,
            "setStackTrace",
            "([Ljava/lang/StackTraceElement;)V",
            &[(&dest).into()],
        )?;
        break;
    }
    Ok(())
}
fn fix(e: &mut JNIEnv, obj: &JObject, method: &str, line: i32) -> Result<()> {
    let current = e.new_object("java/lang/Throwable", "()V", &[])?;
    let frames = JObjectArray::from(e.call_method(current, "getStackTrace", TRACE, &[])?.l()?);
    let mut tail = Vec::new();
    let mut active = false;
    for i in 0..e.get_array_length(&frames)? {
        let f = e.get_object_array_element(&frames, i)?;
        if active {
            if tail.is_empty() {
                // The temporary Throwable owns this new frame. Keeping the same frame
                // preserves the VM's module/loader display flags and source metadata.
                e.set_field(&f, "lineNumber", "I", line.into())?;
            }
            tail.push(e.new_global_ref(f)?);
        } else {
            active = bridge(e, &f, method)?;
        }
    }
    if tail.is_empty() {
        return Ok(());
    }
    let mut pending = vec![e.new_global_ref(obj)?];
    let mut seen = Vec::<GlobalRef>::new();
    while let Some(next) = pending.pop() {
        let mut known = false;
        for prev in &seen {
            if e.is_same_object(prev, &next)? {
                known = true;
                break;
            }
        }
        if known {
            continue;
        }
        e.with_local_frame(128, |e| -> Result<()> {
            fix_one(e, next.as_obj(), method, &tail)?;
            let cause = e
                .call_method(&next, "getCause", "()Ljava/lang/Throwable;", &[])?
                .l()?;
            if !cause.is_null() {
                pending.push(e.new_global_ref(cause)?);
            }
            let list = JObjectArray::from(
                e.call_method(&next, "getSuppressed", "()[Ljava/lang/Throwable;", &[])?
                    .l()?,
            );
            for i in 0..e.get_array_length(&list)? {
                let s = e.get_object_array_element(&list, i)?;
                pending.push(e.new_global_ref(s)?);
            }
            Ok(())
        })?;
        seen.push(next);
    }
    Ok(())
}
pub(super) fn restore(e: &mut JNIEnv, method: &str, line: i32) {
    let Ok(original) = e.exception_occurred() else {
        return;
    };
    if original.is_null() {
        return;
    }
    if e.exception_clear().is_err() {
        return;
    }
    let _ = fix(e, &original, method, line);
    if e.exception_check().unwrap_or(false) {
        let _ = e.exception_clear();
    }
    let _ = e.throw(original);
}
