//! Keep the original Throwable alive across native traversal and writer cleanup.
use crate::java_stack_trace::Site;
use crate::reference_types::{text, Failure, HtsResult};
use jni::{
    objects::{GlobalRef, JObject, JObjectArray, JThrowable},
    JNIEnv,
};

pub(crate) fn native_error(
    env: &mut JNIEnv,
    class: &'static str,
    java_class: &str,
    message: &str,
    sites: &[Site],
) -> HtsResult<Failure> {
    let msg = env.new_string(message)?;
    let thrown = env.new_object(java_class, "(Ljava/lang/String;)V", &[(&msg).into()])?;
    env.throw(JThrowable::from(thrown))?;
    Ok(sites.iter().fold(Failure(3, class.to_owned()), |e, site| {
        site.propagates(env, e)
    }))
}
pub(crate) fn application_failure(
    env: &mut JNIEnv,
    record: &JObject,
    failure: Failure,
    keep: &mut Option<GlobalRef>,
) -> Failure {
    const WALKER: &str = "org.broadinstitute.hellbender.engine.VariantWalker";
    if !env.exception_check().unwrap_or(false) {
        return failure;
    }
    let failure =
        Site::new(WALKER, "lambda$traverse$0", "VariantWalker.java", 104).propagates(env, failure);
    let frame = (|| -> HtsResult<()> {
        let thrown = env.exception_occurred()?;
        env.exception_clear()?;
        *keep = Some(env.new_global_ref(&thrown)?);
        add_variant_stream(env, record, &thrown)?;
        env.throw(thrown)?;
        Ok(())
    })();
    if let Err(error) = frame {
        return error;
    }
    let mut sites = crate::gatk_tool::variantWalkerCallers(false);
    sites[0].line = 1126;
    sites.insert(0, Site::new(WALKER, "traverse", "VariantWalker.java", 102));
    let failure = sites
        .iter()
        .fold(failure, |e, site| site.propagates(env, e));
    if let Err(error) = env.exception_clear() {
        return error.into();
    }
    failure
}
pub(crate) fn finish(env: &mut JNIEnv, primary: &GlobalRef, failure: Failure) -> HtsResult<()> {
    if env.exception_check()? {
        let other = env.exception_occurred()?;
        env.exception_clear()?;
        env.call_method(
            primary.as_obj(),
            "addSuppressed",
            "(Ljava/lang/Throwable;)V",
            &[(&other).into()],
        )?;
    }
    let thrown = env.new_local_ref(primary.as_obj())?;
    env.throw(JThrowable::from(thrown))?;
    Err(crate::java_stack_trace::diagnostic(env, failure, &[]))
}
fn capture_function<'j>(
    env: &mut JNIEnv<'j>,
    function_class: &str,
) -> HtsResult<(JObject<'j>, JObject<'j>)> {
    use jni::objects::JClass;
    const MH: &str = "Ljava/lang/invoke/MethodHandle;";
    let capture = env.new_object("java/lang/Throwable", "()V", &[])?;
    let handle =
        crate::bucket_utils::unreflect(env, "java/lang/Throwable", "fillInStackTrace", &[])?;
    let bound = env
        .call_method(
            handle,
            "bindTo",
            format!("(Ljava/lang/Object;){MH}"),
            &[(&capture).into()],
        )?
        .l()?;
    let obj = env.find_class("java/lang/Object")?;
    let types = env.new_object_array(1, "java/lang/Class", obj)?;
    let mapper = env
        .call_static_method(
            "java/lang/invoke/MethodHandles",
            "dropArguments",
            format!("({MH}I[Ljava/lang/Class;){MH}"),
            &[(&bound).into(), 0.into(), (&types).into()],
        )?
        .l()?;
    let fun: JClass = env.find_class(function_class)?;
    let function = env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            format!("(Ljava/lang/Class;{MH})Ljava/lang/Object;"),
            &[(&fun).into(), (&mapper).into()],
        )?
        .l()?;
    Ok((capture, function))
}

/// Recreate the original JDK stream call boundary over the failing VariantContext.
/// Identity maps and the predicate leave the observed record unchanged.
pub(crate) fn add_variant_stream(
    env: &mut JNIEnv,
    record: &JObject,
    thrown: &JObject,
) -> HtsResult<()> {
    let (capture, consumer) = capture_function(env, "java/util/function/Consumer")?;
    let singleton = env
        .call_static_method(
            "java/util/Collections",
            "singletonList",
            "(Ljava/lang/Object;)Ljava/util/List;",
            &[record.into()],
        )?
        .l()?;
    let it = env
        .call_method(singleton, "iterator", "()Ljava/util/Iterator;", &[])?
        .l()?;
    let source = env.new_object(
        "htsjdk/samtools/util/PeekableIterator",
        "(Ljava/util/Iterator;)V",
        &[(&it).into()],
    )?;
    let split = env
        .call_static_method(
            "java/util/Spliterators",
            "spliteratorUnknownSize",
            "(Ljava/util/Iterator;I)Ljava/util/Spliterator;",
            &[(&source).into(), 0.into()],
        )?
        .l()?;
    let stream = env
        .call_static_method(
            "java/util/stream/StreamSupport",
            "stream",
            "(Ljava/util/Spliterator;Z)Ljava/util/stream/Stream;",
            &[(&split).into(), false.into()],
        )?
        .l()?;
    let identity = env
        .call_static_method(
            "java/util/function/Function",
            "identity",
            "()Ljava/util/function/Function;",
            &[],
        )?
        .l()?;
    let predicate = env
        .call_static_method(
            "java/util/function/Predicate",
            "isEqual",
            "(Ljava/lang/Object;)Ljava/util/function/Predicate;",
            &[record.into()],
        )?
        .l()?;
    let before = env
        .call_method(
            stream,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?;
    let filtered = env
        .call_method(
            before,
            "filter",
            "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
            &[(&predicate).into()],
        )?
        .l()?;
    let after = env
        .call_method(
            filtered,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?;
    env.call_method(
        after,
        "forEach",
        "(Ljava/util/function/Consumer;)V",
        &[(&consumer).into()],
    )?;
    let frames = JObjectArray::from(
        env.call_method(
            capture,
            "getStackTrace",
            "()[Ljava/lang/StackTraceElement;",
            &[],
        )?
        .l()?,
    );
    let mut selected = Vec::new();
    for i in 0..env.get_array_length(&frames)? {
        let frame = env.get_object_array_element(&frames, i)?;
        let class = text(env, &frame, "getClassName")?;
        if class.starts_with("java.util.stream.")
            || matches!(
                class.as_str(),
                "java.util.Iterator" | "java.util.Spliterators$IteratorSpliterator"
            )
        {
            selected.push(frame);
        }
    }
    let retained = env.new_local_ref(thrown)?;
    env.throw(JThrowable::from(retained))?;
    for frame in selected {
        crate::java_stack_trace::append_external(env, &frame)?;
    }
    env.exception_clear()?;
    Ok(())
}
