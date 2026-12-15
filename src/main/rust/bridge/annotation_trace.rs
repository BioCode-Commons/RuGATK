//! Preserve the Java caller and bounded throwable graph across an annotation ABI boundary.
use jni::{
    errors::{Error, Result},
    objects::{JObject, JObjectArray, JThrowable},
    JNIEnv,
};
pub(crate) fn element<'j>(env: &mut JNIEnv<'j>, list: &JObject, index: i32) -> Result<JObject<'j>> {
    env.call_method(list, "get", "(I)Ljava/lang/Object;", &[index.into()])?
        .l()
}

pub(crate) fn null_error<T>(env: &mut JNIEnv, detail: &str) -> Result<T> {
    if vm_option(env, "ShowCodeDetailsInExceptionMessages")? == "false" {
        let exception = env.new_object("java/lang/NullPointerException", "()V", &[])?;
        env.throw(JThrowable::from(exception))?;
    } else {
        env.throw_new("java/lang/NullPointerException", detail)?;
    }
    Err(Error::JavaException)
}

pub(crate) fn vm_option(env: &mut JNIEnv, key: &str) -> Result<String> {
    use jni::objects::JString;
    let ty = env.find_class("com/sun/management/HotSpotDiagnosticMXBean")?;
    let bean = env
        .call_static_method(
            "java/lang/management/ManagementFactory",
            "getPlatformMXBean",
            "(Ljava/lang/Class;)Ljava/lang/management/PlatformManagedObject;",
            &[(&ty).into()],
        )?
        .l()?;
    let name = env.new_string(key)?;
    let option = env
        .call_method(
            bean,
            "getVMOption",
            "(Ljava/lang/String;)Lcom/sun/management/VMOption;",
            &[(&name).into()],
        )?
        .l()?;
    let value = JString::from(
        env.call_method(option, "getValue", "()Ljava/lang/String;", &[])?
            .l()?,
    );
    let text = env.get_string(&value)?.into();
    Ok(text)
}

// Capture the active Java callers only when an exception reached the native method.
// StackWalker is independent of the JVM's limit on frames stored in a Throwable.
fn callers<'j>(env: &mut JNIEnv<'j>) -> Result<JObject<'j>> {
    let lookup = env
        .call_static_method(
            "java/lang/invoke/MethodHandles",
            "publicLookup",
            "()Ljava/lang/invoke/MethodHandles$Lookup;",
            &[],
        )?
        .l()?;
    let stream = env.find_class("java/util/stream/Stream")?;
    let list = env.find_class("java/util/List")?;
    let ty = env
        .call_static_method(
            "java/lang/invoke/MethodType",
            "methodType",
            "(Ljava/lang/Class;)Ljava/lang/invoke/MethodType;",
            &[(&list).into()],
        )?
        .l()?;
    let to_list = env.new_string("toList")?;
    let handle = env.call_method(lookup,"findVirtual","(Ljava/lang/Class;Ljava/lang/String;Ljava/lang/invoke/MethodType;)Ljava/lang/invoke/MethodHandle;",&[(&stream).into(),(&to_list).into(),(&ty).into()])?.l()?;
    let function = env.find_class("java/util/function/Function")?;
    let collect = env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
            &[(&function).into(), (&handle).into()],
        )?
        .l()?;
    let opt = env
        .get_static_field(
            "java/lang/StackWalker$Option",
            "SHOW_REFLECT_FRAMES",
            "Ljava/lang/StackWalker$Option;",
        )?
        .l()?;
    let walker = env
        .call_static_method(
            "java/lang/StackWalker",
            "getInstance",
            "(Ljava/lang/StackWalker$Option;)Ljava/lang/StackWalker;",
            &[(&opt).into()],
        )?
        .l()?;
    env.call_method(
        walker,
        "walk",
        "(Ljava/util/function/Function;)Ljava/lang/Object;",
        &[(&collect).into()],
    )?
    .l()
}

pub(crate) fn restore(
    env: &mut JNIEnv,
    owner_class: &str,
    method_name: &str,
    bridge_method: &str,
    has_cause: bool,
    sites_for: impl Fn(bool) -> Vec<crate::java_stack_trace::Site>,
) {
    use crate::java_stack_trace::visit_pending;
    use crate::reference_types::{text, HtsResult};
    const BRIDGE: &str = "org.rugatk.bindings.Annotations";
    const ELEMENT: &str = "java/lang/StackTraceElement";
    let Ok(original) = env.exception_occurred() else {
        return;
    };
    if original.is_null() {
        return;
    }
    let fixed = (|| -> HtsResult<()> {
        env.exception_clear()?;
        let cause = if has_cause {
            env.call_method(&original, "getCause", "()Ljava/lang/Throwable;", &[])?
                .l()?
        } else {
            JObject::null()
        };
        let limit = vm_option(env, "MaxJavaStackTraceDepth")?
            .parse::<i32>()
            .unwrap_or(0);
        let live = callers(env)?;
        let length = env.call_method(&live, "size", "()I", &[])?.i()?;
        let mut wrapper = None;
        for i in 0..length {
            let f = element(env, &live, i)?;
            let f = env.auto_local(f);
            if text(env, &f, "getClassName")? == owner_class
                && text(env, &f, "getMethodName")? == method_name
            {
                wrapper = Some(i);
                break;
            }
        }
        let Some(wrapper) = wrapper else {
            return Ok(());
        };
        env.throw(&original)?;
        visit_pending(env, |env, error| {
            let frames = JObjectArray::from(
                env.call_method(
                    error,
                    "getStackTrace",
                    "()[Ljava/lang/StackTraceElement;",
                    &[],
                )?
                .l()?,
            );
            let n = env.get_array_length(&frames)?;
            let mut at = None;
            for i in 0..n {
                let f = env.get_object_array_element(&frames, i)?;
                let f = env.auto_local(f);
                let class = text(env, &f, "getClassName")?;
                // The raw reducer's typed accessors stand in for its upstream checkcast sites.
                if (class == BRIDGE && {
                    let method = text(env, &f, "getMethodName")?;
                    method == bridge_method || (bridge_method == "leftAlignApply" && method == "leftAlignVariants")
                })
                    || (bridge_method == "leftAlignApply" && class == owner_class
                        && text(env, &f, "getMethodName")? == "rugatkNextInfoKey")
                    || (bridge_method == "rawGtCombine"
                        && class == "org.rugatk.bindings.RawGtTypes")
                {
                    at = Some(i);
                    break;
                }
            }
            let Some(at) = at else { return Ok(()) };
            let sites = sites_for(!cause.is_null() && env.is_same_object(&cause, error)?);
            let total = at + sites.len() as i32 + length - wrapper - 1;
            let count = if limit > 0 { total.min(limit) } else { total };
            let new = env.new_object_array(count, ELEMENT, JObject::null())?;
            for i in 0..count {
                env.with_local_frame(16,|env| -> HtsResult<()> {
                    let frame = if i < at {
                        env.get_object_array_element(&frames,i)?
                    } else if let Some(site)=sites.get((i-at) as usize) {
                        // The JDK creates each replacement with the real loader, module and format flags.
                        let live_frame=element(env,&live,wrapper)?;
                        let f=env.call_method(live_frame,"toStackTraceElement","()Ljava/lang/StackTraceElement;",&[])?.l()?;
                        // StackFrameInfo caches toStackTraceElement(), so make a distinct element for each site.
                        let ty=env.get_object_class(&f)?;
                        let loader=env.call_method(&f,"getClassLoaderName","()Ljava/lang/String;",&[])?.l()?;
                        let module=env.call_method(&f,"getModuleName","()Ljava/lang/String;",&[])?.l()?;
                        let version=env.call_method(&f,"getModuleVersion","()Ljava/lang/String;",&[])?.l()?;
                        let owner=env.new_string(site.class)?;
                        let method=env.new_string(site.method)?;
                        let file=env.new_string(site.file)?;
                        let out=env.new_object(ty,"(Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;Ljava/lang/String;I)V",&[(&loader).into(),(&module).into(),(&version).into(),(&owner).into(),(&method).into(),(&file).into(),site.line.into()])?;
                        let format=env.get_field(f,"format","B")?.b()?;
                        env.set_field(&out,"format","B",format.into())?;
                        out
                    } else {
                        let f=element(env,&live,wrapper+1+i-at-sites.len() as i32)?;
                        env.call_method(f,"toStackTraceElement","()Ljava/lang/StackTraceElement;",&[])?.l()?
                    };
                    env.set_object_array_element(&new,i,frame)?;
                    Ok(())
                })?;
            }
            env.call_method(
                error,
                "setStackTrace",
                "([Ljava/lang/StackTraceElement;)V",
                &[(&new).into()],
            )?;
            Ok(())
        })
    })();
    if fixed.is_err() || !env.exception_check().unwrap_or(false) {
        let _ = env.exception_clear();
        let _ = env.throw(original);
    }
}
