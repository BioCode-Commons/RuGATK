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
    variant_stream(env, record, thrown, true)
}
fn variant_stream(
    env: &mut JNIEnv,
    record: &JObject,
    thrown: &JObject,
    maps: bool,
) -> HtsResult<()> {
    let (capture, consumer) = capture_function(env, "java/util/function/Consumer")?;
    visit_variant_stream(env, record, &consumer, maps, false)?;
    append_stream_frames(env, thrown, &capture)
}

pub(crate) fn visit_variant_stream(
    env: &mut JNIEnv,
    record: &JObject,
    consumer: &JObject,
    maps: bool,
    ordered: bool,
) -> HtsResult<()> {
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
    // VariantLocusWalker iterates the shard and locus streams directly.
    if ordered && !maps {
        env.call_method(
            stream, "forEachOrdered", "(Ljava/util/function/Consumer;)V", &[consumer.into()],
        )?;
        return Ok(());
    }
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
    let before = if maps {
        env.call_method(
            stream,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?
    } else {
        stream
    };
    let filtered = env
        .call_method(
            before,
            "filter",
            "(Ljava/util/function/Predicate;)Ljava/util/stream/Stream;",
            &[(&predicate).into()],
        )?
        .l()?;
    let after = if maps {
        env.call_method(
            filtered,
            "map",
            "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
            &[(&identity).into()],
        )?
        .l()?
    } else {
        filtered
    };
    env.call_method(
        after,
        if ordered { "forEachOrdered" } else { "forEach" },
        "(Ljava/util/function/Consumer;)V",
        &[consumer.into()],
    )?;
    Ok(())
}
pub(crate) fn append_stream_frames(
    env: &mut JNIEnv,
    thrown: &JObject,
    capture: &JObject,
) -> HtsResult<()> {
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
                "java.util.Iterator"
                    | "java.util.Spliterators$ArraySpliterator"
                    | "java.util.ArrayList$Itr"
                    | "java.util.Spliterators$IteratorSpliterator"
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

pub(crate) fn genotype_flat_map_failure(
    env: &mut JNIEnv,
    vc: &JObject,
    failure: Failure,
) -> Failure {
    const TOOL: &str =
        "org.broadinstitute.hellbender.tools.walkers.mutect.filtering.MTLowHeteroplasmyFilterTool";
    let failure = Site::new(
        TOOL,
        "lambda$isSiteLowHeteroplasmy$2",
        "MTLowHeteroplasmyFilterTool.java",
        109,
    )
    .propagates(env, failure);
    let observed = (|| -> HtsResult<()> {
        let thrown = env.exception_occurred()?;
        if thrown.is_null() {
            return Ok(());
        }
        env.exception_clear()?;
        let (capture, function) = capture_function(env, "java/util/function/Function")?;
        let g = env
            .call_method(
                vc,
                "getGenotypes",
                "()Lhtsjdk/variant/variantcontext/GenotypesContext;",
                &[],
            )?
            .l()?;
        let stream = env
            .call_method(g, "stream", "()Ljava/util/stream/Stream;", &[])?
            .l()?;
        let flat = env
            .call_method(
                stream,
                "flatMap",
                "(Ljava/util/function/Function;)Ljava/util/stream/Stream;",
                &[(&function).into()],
            )?
            .l()?;
        let collector = env
            .call_static_method(
                "java/util/stream/Collectors",
                "toList",
                "()Ljava/util/stream/Collector;",
                &[],
            )?
            .l()?;
        // The capture returns its Throwable where flatMap expects a Stream.
        let collected = env.call_method(
            flat,
            "collect",
            "(Ljava/util/stream/Collector;)Ljava/lang/Object;",
            &[(&collector).into()],
        );
        if let Err(err) = collected {
            let probe = env.exception_occurred()?;
            env.exception_clear()?;
            if !env.is_instance_of(&probe, "java/lang/ClassCastException")? {
                env.throw(probe)?;
                return Err(err.into());
            }
        }
        append_stream_frames(env, &thrown, &capture)?;
        env.throw(thrown)?;
        Ok(())
    })();
    if let Err(error) = observed {
        return error;
    }
    Site::new(
        TOOL,
        "isSiteLowHeteroplasmy",
        "MTLowHeteroplasmyFilterTool.java",
        109,
    )
    .propagates(env, failure)
}
pub(crate) fn multi_pass_failure(
    env: &mut JNIEnv,
    record: &JObject,
    failure: Failure,
    keep: &mut Option<GlobalRef>,
    pass: i32,
) -> Failure {
    const TWO: &str = "org.broadinstitute.hellbender.engine.TwoPassVariantWalker";
    const MULTI: &str = "org.broadinstitute.hellbender.engine.MultiplePassVariantWalker";
    let failure = Site::new(
        TWO,
        "nthPassApply",
        "TwoPassVariantWalker.java",
        if pass == 0 { 17 } else { 19 },
    )
    .propagates(env, failure);
    let failure = Site::new(
        MULTI,
        "lambda$traverse$0",
        "MultiplePassVariantWalker.java",
        40,
    )
    .propagates(env, failure);
    let failure = Site::new(
        MULTI,
        "lambda$traverseVariants$1",
        "MultiplePassVariantWalker.java",
        77,
    )
    .propagates(env, failure);
    if env.exception_check().unwrap_or(false) {
        let observed = (|| -> HtsResult<()> {
            let thrown = env.exception_occurred()?;
            env.exception_clear()?;
            *keep = Some(env.new_global_ref(&thrown)?);
            variant_stream(env, record, &thrown, false)?;
            env.throw(thrown)?;
            Ok(())
        })();
        if let Err(error) = observed {
            return error;
        }
    }
    let failure = Site::new(
        MULTI,
        "traverseVariants",
        "MultiplePassVariantWalker.java",
        75,
    )
    .propagates(env, failure);
    let failure =
        Site::new(MULTI, "traverse", "MultiplePassVariantWalker.java", 40).propagates(env, failure);
    let mut callers = crate::gatk_tool::variantWalkerCallers(false);
    callers[0].line = 1126;
    let failure = callers
        .iter()
        .fold(failure, |err, site| site.propagates(env, err));
    if let Err(error) = env.exception_clear() {
        return error.into();
    }
    failure
}
