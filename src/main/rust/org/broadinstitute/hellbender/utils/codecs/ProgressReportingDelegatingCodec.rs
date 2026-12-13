//! GATK 4.7.0.0 ProgressReportingDelegatingCodec, attached to the original HTSJDK factory.
#![allow(non_snake_case)]
use crate::{
    progress_meter::ProgressMeter,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{JObject, JObjectArray},
    sys::jobject,
    JNIEnv, NativeMethod,
};
use std::{
    cell::RefCell,
    panic::{catch_unwind, AssertUnwindSafe},
};

const HANDLER: &str = "org/biocodecommons/rugatk/bridge/NativeIndexCodec";
const HANDLER_BYTES: &[u8] = include_bytes!(concat!(
    env!("OUT_DIR"),
    "/org/biocodecommons/rugatk/bridge/NativeIndexCodec.class"
));

// IndexFactory invokes its codec synchronously on the indexing thread. Nested invocations
// get independent meters, and the guard removes its meter even after a failed decode.
thread_local! { static METERS: RefCell<Vec<ProgressMeter>> = const { RefCell::new(Vec::new()) }; }
struct MeterScope;
impl Drop for MeterScope {
    fn drop(&mut self) {
        METERS.with(|meters| {
            meters.borrow_mut().pop();
        });
    }
}
fn with_meter<T>(operation: impl FnOnce(&mut ProgressMeter) -> HtsResult<T>) -> HtsResult<T> {
    METERS.with(|meters| {
        let mut meters = meters
            .try_borrow_mut()
            .map_err(|_| Failure(3, "reentrant progress meter callback".into()))?;
        operation(
            meters
                .last_mut()
                .ok_or_else(|| Failure(3, "no active indexing progress meter".into()))?,
        )
    })
}
pub(crate) fn beforeDecode(env: &mut JNIEnv, meter: &mut ProgressMeter) -> HtsResult<()> {
    if !meter.started() {
        meter.start(env)?;
    }
    Ok(())
}
pub(crate) fn onEnd(env: &mut JNIEnv, meter: &mut ProgressMeter) -> HtsResult<()> {
    if meter.started() {
        meter.stop(env)?;
    }
    Ok(())
}
fn dispatch<'j>(
    env: &mut JNIEnv<'j>,
    handler: &JObject,
    proxy: &JObject,
    method: &JObject,
    args: &JObjectArray,
) -> HtsResult<JObject<'j>> {
    let name = text(env, method, "getName")?;
    // The upstream wrapper inherits FeatureCodec.getPathToDataFile's default method.
    if name == "getPathToDataFile" {
        return Ok(env.call_static_method("java/lang/reflect/InvocationHandler","invokeDefault","(Ljava/lang/Object;Ljava/lang/reflect/Method;[Ljava/lang/Object;)Ljava/lang/Object;",&[proxy.into(),method.into(),args.into()])?.l()?);
    }
    let decoding = matches!(name.as_str(), "decodeLoc" | "decode");
    if decoding {
        with_meter(|meter| beforeDecode(env, meter))?;
    }
    let target = env
        .get_field(handler, "delegate", "Ljava/lang/Object;")?
        .l()?;
    let value = match env.call_method(
        method,
        "invoke",
        "(Ljava/lang/Object;[Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&target).into(), args.into()],
    ) {
        Ok(value) => value.l()?,
        Err(error) => {
            if let Some(wrapper) = crate::reference_types::exception_if(
                env,
                "java/lang/reflect/InvocationTargetException",
            )? {
                let cause = env
                    .call_method(wrapper, "getCause", "()Ljava/lang/Throwable;", &[])?
                    .l()?;
                env.throw(jni::objects::JThrowable::from(cause))?;
            }
            return Err(error.into());
        }
    };
    if decoding {
        with_meter(|meter| meter.update_locatable(env, &value))?;
    }
    if name == "isDone" && env.call_method(&value, "booleanValue", "()Z", &[])?.z()? {
        with_meter(|meter| onEnd(env, meter))?;
    }
    Ok(value)
}
extern "system" fn invoke<'j>(
    mut env: JNIEnv<'j>,
    handler: JObject<'j>,
    proxy: JObject<'j>,
    method: JObject<'j>,
    args: JObjectArray<'j>,
) -> jobject {
    let result = catch_unwind(AssertUnwindSafe(|| {
        dispatch(&mut env, &handler, &proxy, &method, &args)
    }));
    let failure = match result {
        Ok(Ok(value)) => return value.into_raw(),
        Ok(Err(failure)) => failure.1,
        Err(_) => "Index progress callback panicked".to_owned(),
    };
    if !env.exception_check().unwrap_or(true) {
        let _ = env.throw_new("java/lang/IllegalStateException", failure);
    }
    std::ptr::null_mut()
}
pub(crate) fn withCodec<'j, T>(
    env: &mut JNIEnv<'j>,
    delegate: &JObject,
    use_codec: impl FnOnce(&mut JNIEnv<'j>, &JObject) -> HtsResult<T>,
) -> HtsResult<T> {
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let class = env.define_class(HANDLER, &loader, HANDLER_BYTES)?;
    env.register_native_methods(&class,&[NativeMethod{name:"invoke".into(),sig:"(Ljava/lang/Object;Ljava/lang/reflect/Method;[Ljava/lang/Object;)Ljava/lang/Object;".into(),fn_ptr:invoke as *mut std::ffi::c_void}])?;
    let handler = env.new_object(class, "(Ljava/lang/Object;)V", &[delegate.into()])?;
    let interface = env.find_class("htsjdk/tribble/FeatureCodec")?;
    let interfaces = env.new_object_array(1, "java/lang/Class", interface)?;
    let proxy=env.call_static_method("java/lang/reflect/Proxy","newProxyInstance","(Ljava/lang/ClassLoader;[Ljava/lang/Class;Ljava/lang/reflect/InvocationHandler;)Ljava/lang/Object;",&[(&loader).into(),(&interfaces).into(),(&handler).into()])?.l()?;
    let meter = ProgressMeter::new(ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES)?;
    METERS.with(|meters| meters.borrow_mut().push(meter));
    let _scope = MeterScope;
    use_codec(env, &proxy)
}
