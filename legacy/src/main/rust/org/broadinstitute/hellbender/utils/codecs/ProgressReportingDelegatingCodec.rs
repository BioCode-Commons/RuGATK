//! GATK 4.7.0.0 ProgressReportingDelegatingCodec, attached to the original HTSJDK factory.
#![allow(non_snake_case)]
use crate::{
    progress_meter::ProgressMeter,
    reference_types::{text, Failure, HtsResult},
};
use jni::{
    objects::{GlobalRef, JFieldID, JMethodID, JObject, JObjectArray, JValue},
    signature::{Primitive, ReturnType},
    sys::jobject,
    JNIEnv, NativeMethod,
};
use std::{
    cell::{OnceCell, RefCell},
    panic::{catch_unwind, AssertUnwindSafe},
    rc::Rc,
};

const HANDLER: &str = "org/biocodecommons/rugatk/bridge/NativeIndexCodec";
const HANDLER_BYTES: &[u8] = include_bytes!(concat!(
    env!("OUT_DIR"),
    "/org/biocodecommons/rugatk/bridge/NativeIndexCodec.class"
));

// IndexFactory invokes its codec synchronously on the indexing thread. Nested invocations
// get independent meters, and the guard removes its meter even after a failed decode.
thread_local! { static METERS: RefCell<Vec<ProgressMeter>> = const { RefCell::new(Vec::new()) }; }
// Keep the Method objects from the active JDK Proxy along with their JNI method IDs.
// A different Method object still follows the same name-based dispatch.
struct CodecCalls {
    delegate: JFieldID,
    invoke: JMethodID,
    boolean_value: JMethodID,
    decode_loc: OnceCell<GlobalRef>,
    is_done: OnceCell<GlobalRef>,
}
#[derive(Clone, Copy, PartialEq, Eq)]
enum CodecMethod {
    Decode,
    IsDone,
    PathToDataFile,
    Other,
}
impl CodecCalls {
    fn classify(&self, env: &mut JNIEnv, method: &JObject) -> HtsResult<CodecMethod> {
        for (kind, slot) in [
            (CodecMethod::Decode, &self.decode_loc),
            (CodecMethod::IsDone, &self.is_done),
        ] {
            if let Some(cached) = slot.get() {
                if env.is_same_object(method, cached.as_obj())? {
                    return Ok(kind);
                }
            }
        }
        let role = match text(env, method, "getName")?.as_str() {
            "decodeLoc" => {
                if self.decode_loc.get().is_none() {
                    let _ = self.decode_loc.set(env.new_global_ref(method)?);
                }
                CodecMethod::Decode
            }
            "decode" => CodecMethod::Decode,
            "isDone" => {
                if self.is_done.get().is_none() {
                    let _ = self.is_done.set(env.new_global_ref(method)?);
                }
                CodecMethod::IsDone
            }
            "getPathToDataFile" => CodecMethod::PathToDataFile,
            _ => CodecMethod::Other,
        };
        Ok(role)
    }
}
thread_local! { static CALLS: RefCell<Vec<Rc<CodecCalls>>> = const { RefCell::new(Vec::new()) }; }
struct MeterScope;
impl Drop for MeterScope {
    fn drop(&mut self) {
        CALLS.with(|calls| {
            calls.borrow_mut().pop();
        });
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
    let calls = CALLS
        .with(|v| v.borrow().last().cloned())
        .ok_or_else(|| Failure(3, "no active indexing codec".into()))?;
    let role = calls.classify(env, method)?;
    // The upstream wrapper inherits FeatureCodec.getPathToDataFile's default method.
    if role == CodecMethod::PathToDataFile {
        return Ok(env.call_static_method("java/lang/reflect/InvocationHandler","invokeDefault","(Ljava/lang/Object;Ljava/lang/reflect/Method;[Ljava/lang/Object;)Ljava/lang/Object;",&[proxy.into(),method.into(),args.into()])?.l()?);
    }
    let decoding = role == CodecMethod::Decode;
    if decoding {
        with_meter(|meter| beforeDecode(env, meter))?;
    }
    let target = env
        .get_field_unchecked(handler, calls.delegate, ReturnType::Object)?
        .l()?;
    // invoke is Method.invoke(Object,Object[]); preserve its dispatch and exception path.
    let value = match unsafe {
        env.call_method_unchecked(
            method,
            calls.invoke,
            ReturnType::Object,
            &[
                JValue::Object(&target).as_jni(),
                JValue::Object(args.as_ref()).as_jni(),
            ],
        )
    } {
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
    if role == CodecMethod::IsDone
        && unsafe {
            // Reflection boxes the primitive boolean returned by FeatureCodec.isDone.
            env.call_method_unchecked(
                &value,
                calls.boolean_value,
                ReturnType::Primitive(Primitive::Boolean),
                &[],
            )
        }?
        .z()?
    {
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
    let calls = CodecCalls {
        delegate: env.get_field_id(&class, "delegate", "Ljava/lang/Object;")?,
        invoke: env.get_method_id(
            "java/lang/reflect/Method",
            "invoke",
            "(Ljava/lang/Object;[Ljava/lang/Object;)Ljava/lang/Object;",
        )?,
        boolean_value: env.get_method_id("java/lang/Boolean", "booleanValue", "()Z")?,
        decode_loc: OnceCell::new(),
        is_done: OnceCell::new(),
    };
    let handler = env.new_object(class, "(Ljava/lang/Object;)V", &[delegate.into()])?;
    let interface = env.find_class("htsjdk/tribble/FeatureCodec")?;
    let interfaces = env.new_object_array(1, "java/lang/Class", interface)?;
    let proxy=env.call_static_method("java/lang/reflect/Proxy","newProxyInstance","(Ljava/lang/ClassLoader;[Ljava/lang/Class;Ljava/lang/reflect/InvocationHandler;)Ljava/lang/Object;",&[(&loader).into(),(&interfaces).into(),(&handler).into()])?.l()?;
    let meter = ProgressMeter::new(ProgressMeter::DEFAULT_SECONDS_BETWEEN_UPDATES)?;
    CALLS.with(|items| items.borrow_mut().push(Rc::new(calls)));
    METERS.with(|meters| meters.borrow_mut().push(meter));
    let _scope = MeterScope;
    use_codec(env, &proxy)
}
