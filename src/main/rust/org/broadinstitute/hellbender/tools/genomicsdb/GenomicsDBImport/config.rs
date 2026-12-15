//! GenomicsDBImport's FeatureReader factories and batch callbacks.
//! Objects are owned by the JVM, including the map and iterator references.
//! A callback may be invoked on a GenomicsDB worker after the caller returns.
#![allow(non_snake_case)]
use crate::{
    bucket_utils::getPrefetchingWrapperForBuffer,
    gatk_variant_context_utils::isUnmixedMnpIgnoringNonRef,
    io_utils,
    java_stack_trace::Site,
    logging_utils::log,
    reference_types::{exception_if, text, HtsResult},
    sample_name_map::SampleNameMap,
    simple_interval::SimpleInterval,
};
use jni::{
    objects::{GlobalRef,JClass,JFieldID,JMethodID,JObject,JThrowable,JValue,WeakRef},
    signature::{Primitive,ReturnType},
    sys::{jboolean, jobject},
    JNIEnv, NativeMethod,
};
use std::panic::{catch_unwind, AssertUnwindSafe};

const OWNER: &str = "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport";
const READER: &str = "org/biocodecommons/rugatk/bridge/ImportFeatureReader";
const ITER: &str = "org/biocodecommons/rugatk/bridge/NoMnpIterator";
const CALLBACKS: &str = "org/biocodecommons/rugatk/bridge/ImportCallbacks";
const BAD: &str = "org/broadinstitute/hellbender/exceptions/UserException$BadInput";
const PATH: &str = "Ljava/nio/file/Path;";
const COUNTER: &str = "Ljava/util/concurrent/atomic/AtomicInteger;";
const ITERATOR: &str = "()Lhtsjdk/tribble/CloseableTribbleIterator;";
const QUERY: &str = "(Ljava/lang/String;II)Lhtsjdk/tribble/CloseableTribbleIterator;";
const LOCUS: &str = "(Lhtsjdk/samtools/util/Locatable;)Lhtsjdk/tribble/CloseableTribbleIterator;";

pub struct ImportInputs<'a> {
    pub inputPreloadExecutorService: Option<&'a InputPreloadExecutorService>,
    pub vcfBufferSizePerSample: i64,
    pub segmentSize: i64,
    pub doIncrementalImport: bool,
    pub doConsolidation: bool,
    pub sharedPosixFSOptimizations: bool,
    pub validateSampleToReaderMap: bool,
    pub bypassFeatureReader: bool,
    /// The original argument (possibly zero), used by the completion callback.
    pub batchSize: i32,
    pub cloudPrefetchBuffer: i32,
    pub cloudIndexPrefetchBuffer: i32,
    pub callsetMapJSONFile: &'a str,
    pub vidMapJSONFile: &'a str,
    pub vcfHeaderFile: &'a str,
}

fn install(env: &mut JNIEnv) -> HtsResult<()> {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = LOCK
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    crate::gatk_path::install(env)?;
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    macro_rules! class {
        ($name:expr,$file:literal,$methods:expr) => {{
            if env.find_class($name).is_err() {
                if exception_if(env, "java/lang/NoClassDefFoundError")?.is_none() {
                    return Err(jni::errors::Error::JavaException.into());
                }
                let data = include_bytes!(concat!(env!("OUT_DIR"), "/", $file, ".class"));
                let c = env.define_class($name, &loader, data)?;
                let methods: &[NativeMethod] = $methods;
                if !methods.is_empty() {
                    env.register_native_methods(&c, methods)?;
                }
            }
        }};
    }
    macro_rules! method {
        ($name:literal,$sig:expr,$func:ident) => {
            NativeMethod {
                name: $name.into(),
                sig: $sig.into(),
                fn_ptr: $func as *mut std::ffi::c_void,
            }
        };
    }
    class!(
        PRELOAD_TASK,
        "ReaderInitializer",
        &[method!("call", "()Ljava/lang/Object;", initializeReader)]
    );
    class!(
        INITIALIZED,
        "InitializedQueryWrapper",
        &[
            method!("close", "()V", close),
            method!("getHeader", "()Ljava/lang/Object;", getHeader),
            method!("getSequenceNames", "()Ljava/util/List;", unsupportedNames),
            method!("query", QUERY, initializedQuery),
            method!("iterator", ITERATOR, unsupportedIterator),
        ]
    );
    class!(BAD, "UserException$BadInput", &[]);
    class!(
        ITER,
        "NoMnpIterator",
        &[
            method!("close", "()V", close),
            method!("iterator", "()Ljava/util/Iterator;", itself),
            method!("hasNext", "()Z", hasNext),
            method!("next", "()Ljava/lang/Object;", next),
        ]
    );
    class!(
        READER,
        "ImportFeatureReader",
        &[
            method!("close", "()V", close),
            method!("isQueryable", "()Z", isQueryable),
            method!("getHeader", "()Ljava/lang/Object;", getHeader),
            method!("getSequenceNames", "()Ljava/util/List;", getSequenceNames),
            method!("query", QUERY, query),
            method!("query", LOCUS, queryLocus),
            method!("iterator", ITERATOR, iterator),
        ]
    );
    class!(
        CALLBACKS,
        "ImportCallbacks",
        &[
            method!(
                "apply",
                "(Ljava/lang/Object;Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                createSampleToReaderMap
            ),
            method!(
                "apply",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                logMessageOnBatchCompletion
            ),
        ]
    );
    Ok(())
}

/// Never unwind through a Java frame. Keep any pending HTSJDK exception intact.
fn callback<'j, T: Default>(
    env: &mut JNIEnv<'j>,
    body: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<T>,
) -> T {
    let message = match catch_unwind(AssertUnwindSafe(|| body(env))) {
        Ok(Ok(t)) => return t,
        Ok(Err(e)) => e.1,
        Err(_) => "GenomicsDBImport callback panicked".to_owned(),
    };
    if !env.exception_check().unwrap_or(true) {
        let _ = env.throw_new("java/lang/IllegalStateException", message);
    }
    T::default()
}
fn delegate<'j>(env: &mut JNIEnv<'j>, this: &JObject) -> HtsResult<JObject<'j>> {
    Ok(env.get_field(this, "delegate", "Ljava/lang/Object;")?.l()?)
}
extern "system" fn close(mut env: JNIEnv, this: JObject) {
    callback(&mut env, |env| {
        let inner = delegate(env, &this)?;
        env.call_method(inner, "close", "()V", &[])?;
        Ok(())
    })
}
extern "system" fn itself(_env: JNIEnv, this: JObject) -> jobject {
    this.into_raw()
}
// Method and field descriptors are invariant across all records from a reader.
// Cache only identifiers: a weak reference checks the generated class without
// retaining a class loader, a callback, a reader, or a particular JVM thread.
struct IteratorCalls {
    wrapper: WeakRef,
    iterator: WeakRef,
    delegate: JFieldID,
    has_next: JMethodID,
    next: JMethodID,
}
impl IteratorCalls {
    fn resolve(env: &mut JNIEnv, owner: &JClass) -> HtsResult<Self> {
        let iterator = env.find_class("java/util/Iterator")?;
        Ok(Self {
            wrapper: env.new_weak_ref(owner)?.ok_or("null iterator wrapper")?,
            iterator: env.new_weak_ref(&iterator)?.ok_or("null Iterator class")?,
            delegate: env.get_field_id(owner, "delegate", "Ljava/lang/Object;")?,
            has_next: env.get_method_id(&iterator, "hasNext", "()Z")?,
            next: env.get_method_id(&iterator, "next", "()Ljava/lang/Object;")?,
        })
    }
}

/// Match the wrapper class before using its field ID. A second class loader
/// resolves its own IDs instead of borrowing the first loader's field layout.
fn withIterator<'j, T>(
    env: &mut JNIEnv<'j>,
    this: &JObject,
    body: impl FnOnce(&mut JNIEnv<'j>, &IteratorCalls, JObject<'j>, bool) -> HtsResult<T>,
) -> HtsResult<T> {
    static FIRST: std::sync::OnceLock<IteratorCalls> = std::sync::OnceLock::new();
    let owner = env.get_object_class(this)?;
    if FIRST.get().is_none() {
        let _ = FIRST.set(IteratorCalls::resolve(env, &owner)?);
    }
    let first = FIRST.get().expect("iterator calls installed");
    let alternate;
    let calls = if first.wrapper.is_same_object(env, &owner)? {
        first
    } else {
        alternate = IteratorCalls::resolve(env, &owner)?;
        &alternate
    };
    let inner = env
        .get_field_unchecked(this, calls.delegate, ReturnType::Object)?
        .l()?;
    let class = JClass::from(
        calls
            .iterator
            .upgrade_local(env)?
            .ok_or("Iterator class unloaded")?,
    );
    if inner.is_null() || !env.is_instance_of(&inner, &class)? {
        return Err("Invalid iterator delegate".into());
    }
    // SAFETY: the live receiver implements Iterator; hasNext and next retain
    // their original virtual dispatch, argument count and exact return types.
    let present = unsafe {
        env.call_method_unchecked(
            &inner,
            calls.has_next,
            ReturnType::Primitive(Primitive::Boolean),
            &[],
        )
    }?
    .z()?;
    body(env, calls, inner, present)
}

extern "system" fn hasNext(mut env: JNIEnv, this: JObject) -> jboolean {
    callback(&mut env, |env| {
        withIterator(env, &this, |_, _, _, present| Ok(present.into()))
    })
}
// The Java compiler emitted both the typed next() and its erased
// Iterator bridge. Our native callback occupies one frame for both.
fn mnpTrace(env: &mut JNIEnv, ex: &JObject) -> HtsResult<()> {
    let frames = jni::objects::JObjectArray::from(
        env.call_method(ex, "getStackTrace", "()[Ljava/lang/StackTraceElement;", &[])?.l()?,
    );
    let n = env.get_array_length(&frames)?;
    if n == 0 {
        return Ok(());
    }
    let limit = crate::annotation_trace::vm_option(env, "MaxJavaStackTraceDepth")?
        .parse::<i32>().map_err(|_| "Invalid MaxJavaStackTraceDepth")?;
    let count = if limit > 0 { (n + 1).min(limit) } else { n + 1 };
    let trace = env.new_object_array(count, "java/lang/StackTraceElement", JObject::null())?;
    for i in 0..count.min(2) {
        let site = crate::java_stack_trace::Site::new(
            "org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport$1$NoMnpIterator",
            "next", "GenomicsDBImport.java", if i == 0 { 997 } else { 986 },
        );
        let frame = site.element(env)?;
        env.set_object_array_element(&trace, i, frame)?;
    }
    if count > 2 {
        env.call_static_method("java/lang/System", "arraycopy", "(Ljava/lang/Object;ILjava/lang/Object;II)V",
            &[(&frames).into(), 1.into(), (&trace).into(), 2.into(), (count - 2).into()])?;
    }
    env.call_method(ex, "setStackTrace", "([Ljava/lang/StackTraceElement;)V", &[(&trace).into()])?;
    Ok(())
}

extern "system" fn next(mut env: JNIEnv, this: JObject) -> jobject {
    callback(&mut env, |env| {
        withIterator(env, &this, |env, calls, inner, present| {
            if !present {
                let ex = env.new_object("java/util/NoSuchElementException", "()V", &[])?;
                env.throw(JThrowable::from(ex))?;
                return Ok(std::ptr::null_mut());
            }
            // SAFETY: withIterator validated the receiver against the declaring
            // Iterator class. next() takes no arguments and returns Object.
            let vc =
                unsafe { env.call_method_unchecked(&inner, calls.next, ReturnType::Object, &[]) }?
                    .l()?;
            if isUnmixedMnpIgnoringNonRef(env, &vc)? {
                let contig = env
                    .call_method(&vc, "getContig", "()Ljava/lang/String;", &[])?
                    .l()?;
                let start = env.call_method(&vc, "getStart", "()I", &[])?.i()?;
                let path = env.get_field(&this, "path", PATH)?.l()?;
                let absolute = env
                    .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                    .l()?;
                let position = env
                    .call_static_method(
                        "java/lang/Integer",
                        "valueOf",
                        "(I)Ljava/lang/Integer;",
                        &[start.into()],
                    )?
                    .l()?;
                let message = crate::logging_utils::formatJava(
                    env,
                    concat!(
                        "Bad input: GenomicsDBImport does not support GVCFs with MNPs. ",
                        "MNP found at %1s:%2d in VCF %3s"
                    ),
                    &[&contig, &position, &absolute],
                )?;
                let ex = env.new_object(BAD, "(Ljava/lang/String;)V", &[(&message).into()])?;
                mnpTrace(env, &ex)?;
                env.throw(JThrowable::from(ex))?;
                return Ok(std::ptr::null_mut());
            }
            Ok(vc.into_raw())
        })
    })
}
extern "system" fn isQueryable(mut env: JNIEnv, this: JObject) -> jboolean {
    callback(&mut env, |env| {
        let reader = delegate(env, &this)?;
        Ok(env
            .call_method(reader, "isQueryable", "()Z", &[])?
            .z()?
            .into())
    })
}
extern "system" fn getSequenceNames(mut env: JNIEnv, this: JObject) -> jobject {
    callback(&mut env, |env| {
        let reader = delegate(env, &this)?;
        Ok(env
            .call_method(reader, "getSequenceNames", "()Ljava/util/List;", &[])?
            .l()?
            .into_raw())
    })
}
extern "system" fn getHeader(mut env: JNIEnv, this: JObject) -> jobject {
    callback(&mut env, |env| {
        let reader = delegate(env, &this)?;
        Ok(env
            .call_method(reader, "getHeader", "()Ljava/lang/Object;", &[])?
            .l()?
            .into_raw())
    })
}
fn wrap<'j>(
    env: &mut JNIEnv<'j>,
    class: &str,
    inner: &JObject,
    path: &JObject,
) -> HtsResult<JObject<'j>> {
    let value = env.new_object(class, "(Ljava/lang/Object;)V", &[inner.into()])?;
    env.set_field(&value, "path", PATH, path.into())?;
    Ok(value)
}
fn noMnpIterator(
    env: &mut JNIEnv,
    this: &JObject,
    name: &str,
    signature: &str,
    args: &[JValue],
) -> HtsResult<jobject> {
    let reader = delegate(env, this)?;
    let inner = env.call_method(reader, name, signature, args)?.l()?;
    let path = env.get_field(this, "path", PATH)?.l()?;
    Ok(wrap(env, ITER, &inner, &path)?.into_raw())
}
extern "system" fn query(
    mut env: JNIEnv,
    this: JObject,
    chr: JObject,
    start: i32,
    end: i32,
) -> jobject {
    callback(&mut env, |env| {
        noMnpIterator(
            env,
            &this,
            "query",
            QUERY,
            &[(&chr).into(), start.into(), end.into()],
        )
    })
}
extern "system" fn queryLocus(mut env: JNIEnv, this: JObject, locus: JObject) -> jobject {
    callback(&mut env, |env| {
        noMnpIterator(env, &this, "query", LOCUS, &[(&locus).into()])
    })
}
extern "system" fn iterator(mut env: JNIEnv, this: JObject) -> jobject {
    callback(&mut env, |env| {
        noMnpIterator(env, &this, "iterator", ITERATOR, &[])
    })
}

fn absoluteUri<'j>(env: &mut JNIEnv<'j>, path: &JObject) -> HtsResult<JObject<'j>> {
    if path.is_null() {
        return Ok(JObject::null());
    }
    let abs = env
        .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(abs, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    Ok(env
        .call_method(uri, "toString", "()Ljava/lang/String;", &[])?
        .l()?)
}

// Preserve the actual library frames before and after the callback.
// Only the ABI frame corresponds to code implemented on this side of JNI.
fn readerTrace(env: &mut JNIEnv, error: &JObject, location: Site) -> HtsResult<()> {
    let frames = jni::objects::JObjectArray::from(
        env.call_method(error, "getStackTrace", "()[Ljava/lang/StackTraceElement;", &[])?.l()?,
    );
    let n = env.get_array_length(&frames)?;
    for i in 0..n {
        let frame = env.get_object_array_element(&frames, i)?;
        let frame = env.auto_local(frame);
        if !env.call_method(&frame, "isNativeMethod", "()Z", &[])?.z()? {
            continue;
        }
        let site = |method, line| Site::new(OWNER, method, "GenomicsDBImport.java", line);
        let mut sites = vec![location];
        match text(env, &frame, "getClassName")?.as_str() {
            "org.biocodecommons.rugatk.bridge.ReaderInitializer" => {
                if location.method == "getReaderFromPath" {
                    sites.push(site("lambda$getFeatureReadersInParallel$8", 929));
                }
            }
            "org.biocodecommons.rugatk.bridge.ImportCallbacks" => {
                if location.method == "getReaderFromPath" {
                    sites.push(site("getFeatureReadersSerially", 958));
                    sites.push(site("createSampleToReaderMap", 725));
                } else {
                    sites.push(Site::java_base("java.util.LinkedHashMap", "forEach", "LinkedHashMap.java", 721));
                    sites.push(site("getFeatureReadersInParallel", 936));
                    sites.push(site("createSampleToReaderMap", 724));
                }
            }
            _ => continue,
        }
        let limit = crate::annotation_trace::vm_option(env, "MaxJavaStackTraceDepth")?
            .parse::<i32>().map_err(|_| "Invalid MaxJavaStackTraceDepth")?;
        let full = n - 1 + sites.len() as i32;
        let count = if limit > 0 { full.min(limit) } else { full };
        let trace = env.new_object_array(count, "java/lang/StackTraceElement", JObject::null())?;
        for j in 0..count {
            let relative = j - i;
            let value = if j < i {
                env.get_object_array_element(&frames, j)?
            } else if let Some(site) = sites.get(relative as usize) {
                site.element(env)?
            } else {
                env.get_object_array_element(&frames, j + 1 - sites.len() as i32)?
            };
            let value = env.auto_local(value);
            env.set_object_array_element(&trace, j, &value)?;
        }
        env.call_method(error, "setStackTrace", "([Ljava/lang/StackTraceElement;)V", &[(&trace).into()])?;
        break;
    }
    Ok(())
}

fn getReaderFromPath<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    index: &JObject,
    prefetch: i32,
    index_prefetch: i32,
) -> HtsResult<JObject<'j>> {
    let uri = absoluteUri(env, path)?;
    let index_uri = absoluteUri(env, index)?;
    let codec = env.new_object("htsjdk/variant/vcf/VCFCodec", "()V", &[])?;
    let data = getPrefetchingWrapperForBuffer(env, prefetch)?;
    let indices = getPrefetchingWrapperForBuffer(env, index_prefetch)?;
    let reader=env.call_static_method(
        "htsjdk/tribble/AbstractFeatureReader","getFeatureReader",
        "(Ljava/lang/String;Ljava/lang/String;Lhtsjdk/tribble/FeatureCodec;ZLjava/util/function/Function;Ljava/util/function/Function;)Lhtsjdk/tribble/AbstractFeatureReader;",
        &[(&uri).into(),(&index_uri).into(),(&codec).into(),true.into(),(&data).into(),(&indices).into()]);
    match reader {
        Ok(reader) => wrap(env, READER, &reader.l()?, path),
        Err(err) => {
            let Some(cause) = exception_if(env, "htsjdk/tribble/TribbleException")? else {
                return Err(err.into());
            };
            let path = text(env, &uri, "toString")?;
            let reason = text(env, &cause, "getMessage")?;
            let message = env.new_string(format!(
                "Failed to create reader from {path} because of the following error:\n\t{reason}"
            ))?;
            let ex = env.new_object(
                "org/broadinstitute/hellbender/exceptions/UserException",
                "(Ljava/lang/String;Ljava/lang/Throwable;)V",
                &[(&message).into(), (&cause).into()],
            )?;
            let open = |line| Site::new(OWNER, "getReaderFromPath", "GenomicsDBImport.java", line);
            readerTrace(env, &cause, open(977))?;
            readerTrace(env, &ex, open(1026))?;
            env.throw(JThrowable::from(ex))?;
            Err(err.into())
        }
    }
}

fn sampleNames<'j>(env: &mut JNIEnv<'j>, map: &JObject) -> HtsResult<JObject<'j>> {
    let keys = env
        .call_method(map, "keySet", "()Ljava/util/Set;", &[])?
        .l()?;
    Ok(env.new_object(
        "java/util/ArrayList",
        "(Ljava/util/Collection;)V",
        &[(&keys).into()],
    )?)
}
fn pathFor<'j>(env: &mut JNIEnv<'j>, map: &JObject, key: &JObject) -> HtsResult<JObject<'j>> {
    let value = env
        .call_method(
            map,
            "get",
            "(Ljava/lang/Object;)Ljava/lang/Object;",
            &[key.into()],
        )?
        .l()?;
    if value.is_null() {
        return Ok(JObject::null());
    }
    let raw = text(env, &value, "toString")?;
    io_utils::getPath(env, &raw)
}
fn getFeatureReadersSerially<'j>(
    env: &mut JNIEnv<'j>,
    this: &JObject,
    paths: &JObject,
    batchSize: i32,
    index: i32,
) -> HtsResult<JObject<'j>> {
    let readers = env.new_object("java/util/TreeMap", "()V", &[])?;
    let names = sampleNames(env, paths)?;
    let indices = env.get_field(this, "indices", "Ljava/util/Map;")?.l()?;
    let prefetch = env.get_field(this, "cloudPrefetchBuffer", "I")?.i()?;
    let index_prefetch = env.get_field(this, "cloudIndexPrefetchBuffer", "I")?.i()?;
    let count = env.call_method(paths, "size", "()I", &[])?.i()?;
    for i in index..count.min(index.wrapping_add(batchSize)) {
        env.with_local_frame(64, |env| -> HtsResult<()> {
            let key = env
                .call_method(&names, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let path = pathFor(env, paths, &key)?;
            let index = pathFor(env, &indices, &key)?;
            let reader = getReaderFromPath(env, &path, &index, prefetch, index_prefetch)?;
            env.call_method(
                &readers,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&key).into(), (&reader).into()],
            )?;
            Ok(())
        })?;
    }
    Ok(readers)
}

extern "system" fn createSampleToReaderMap(
    mut env: JNIEnv,
    this: JObject,
    paths: JObject,
    batchSize: JObject,
    index: JObject,
) -> jobject {
    callback(&mut env, |env| {
        let size = env.call_method(batchSize, "intValue", "()I", &[])?.i()?;
        let index = env.call_method(index, "intValue", "()I", &[])?.i()?;
        let executor = env.get_field(&this, "executor", EXECUTOR)?.l()?;
        let readers = if executor.is_null() {
            getFeatureReadersSerially(env, &this, &paths, size, index)?
        } else {
            getFeatureReadersInParallel(env, &this, &executor, &paths, size, index)?
        };
        let counter = env.get_field(&this, "batchCount", COUNTER)?.l()?;
        let batch = env.call_method(counter, "get", "()I", &[])?.i()?;
        let n = env.call_method(&readers, "size", "()I", &[])?.i()?;
        log(
            env,
            OWNER,
            "info",
            &format!("Importing batch {batch} with {n} samples"),
        )?;
        Ok(readers.into_raw())
    })
}

extern "system" fn logMessageOnBatchCompletion(
    mut env: JNIEnv,
    this: JObject,
    arg: JObject,
) -> jobject {
    callback(&mut env, |env| {
        let batch = env.get_field(&arg, "batchCount", "I")?.i()?;
        let total = env.get_field(&arg, "totalBatchCount", "I")?.i()?;
        log(
            env,
            OWNER,
            "info",
            &format!("Done importing batch {batch}/{total}"),
        )?;
        log(
            env,
            OWNER,
            "debug",
            &format!("List of samples imported in batch {batch}:"),
        )?;
        let paths = delegate(env, &this)?;
        let count = env.call_method(&paths, "size", "()I", &[])?.i()?;
        let requested = env.get_field(&this, "batchSize", "I")?.i()?;
        let size = if requested == 0 { count } else { requested };
        let start = batch.wrapping_sub(1).wrapping_mul(size);
        let stop = batch.wrapping_mul(size);
        let names = sampleNames(env, &paths)?;
        for i in 0..count {
            if i < start || i >= stop {
                continue;
            }
            env.with_local_frame(8, |env| -> HtsResult<()> {
                let value = env
                    .call_method(&names, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                    .l()?;
                let sample = text(env, &value, "toString")?;
                log(env, OWNER, "debug", &format!("\t{sample}"))
            })?;
        }
        let counter = env.get_field(&this, "batchCount", COUNTER)?.l()?;
        env.call_method(counter, "set", "(I)V", &[batch.wrapping_add(1).into()])?;
        Ok(std::ptr::null_mut())
    })
}

/// The caller selects generatePartitionListFromWorkspace for absent intervals
/// or generatePartitionListFromIntervals otherwise, before constructing the config.
pub fn createImportConfig<'j>(
    env: &mut JNIEnv<'j>,
    input: &ImportInputs,
    batchSize: i32,
    partitions: &JObject,
    mergedHeaderLines: &JObject,
    sampleNameMap: &SampleNameMap,
) -> HtsResult<JObject<'j>> {
    env.with_local_frame_returning_local(96,|env|{
        const PB:&str="org/genomicsdb/model/GenomicsDBImportConfiguration$ImportConfiguration";
        let builder=env.call_static_method(PB,"newBuilder",format!("()L{PB}$Builder;"),&[])?.l()?;
        for (name,sig,arg) in [
            ("addAllColumnPartitions","Ljava/lang/Iterable;",partitions.into()),
            ("setSizePerColumnPartition","J",input.vcfBufferSizePerSample.into()),
            ("setFailIfUpdating","Z",(!input.doIncrementalImport).into()),
            ("setSegmentSize","J",input.segmentSize.into()),
            ("setConsolidateTiledbArrayAfterLoad","Z",input.doConsolidation.into()),
            ("setEnableSharedPosixfsOptimizations","Z",input.sharedPosixFSOptimizations.into()),
        ]{
            env.call_method(&builder,name,format!("({sig})L{PB}$Builder;"),&[arg])?;
        }
        let config=env.call_method(&builder,"build",format!("()L{PB};"),&[])?.l()?;
        install(env)?;
        let paths=sampleNameMap.getSampleNameToVcfPath();
        let callbacks=env.new_object(CALLBACKS,"(Ljava/lang/Object;)V",&[paths.into()])?;
        if let Some(service) = input.inputPreloadExecutorService {
            env.set_field(&callbacks,"executor",EXECUTOR,service.executor.as_obj().into())?;
            env.set_field(&callbacks,"interval",INTERVAL,service.interval.as_obj().into())?;
        }
        let count=env.new_object("java/util/concurrent/atomic/AtomicInteger","(I)V",&[1.into()])?;
        env.set_field(&callbacks,"batchCount",COUNTER,(&count).into())?;
        env.set_field(&callbacks,"indices","Ljava/util/Map;",sampleNameMap.indexMap().into())?;
        for (name,value) in [("batchSize",input.batchSize),("cloudPrefetchBuffer",input.cloudPrefetchBuffer),("cloudIndexPrefetchBuffer",input.cloudIndexPrefetchBuffer)]{
            env.set_field(&callbacks,name,"I",value.into())?;
        }
        let none=JObject::null();
        let factory=if input.bypassFeatureReader{&none}else{&callbacks};
        let result=env.new_object("org/genomicsdb/model/ImportConfig",
            format!("(L{PB};ZZILjava/util/Set;Ljava/util/Map;Lorg/genomicsdb/model/ImportConfig$Func;Z)V"),
            &[(&config).into(),input.validateSampleToReaderMap.into(),true.into(),batchSize.into(),mergedHeaderLines.into(),paths.into(),factory.into(),input.doIncrementalImport.into()])?;
        for (name,value) in [("setOutputCallsetmapJsonFile",input.callsetMapJSONFile),("setOutputVidmapJsonFile",input.vidMapJSONFile),("setOutputVcfHeaderFile",input.vcfHeaderFile)]{
            let value=env.new_string(value)?;
            env.call_method(&result,name,"(Ljava/lang/String;)V",&[(&value).into()])?;
        }
        env.call_method(&result,"setUseSamplesInOrder","(Z)V",&[true.into()])?;
        env.call_method(&result,"setFunctionToCallOnBatchCompletion","(Ljava/util/function/Function;)V",&[(&callbacks).into()])?;
        Ok(result)
    })
}

// One executor per tool invocation. Each submitted Callable owns its captures in
// the JVM so a queued/running task cannot outlive a borrowed Rust stack frame.
const PRELOAD_TASK: &str = "org/biocodecommons/rugatk/bridge/ReaderInitializer";
const INITIALIZED: &str = "org/biocodecommons/rugatk/bridge/InitializedQueryWrapper";
const EXECUTOR: &str = "Ljava/util/concurrent/ExecutorService;";
const INTERVAL: &str = "Lhtsjdk/samtools/util/Interval;";
const REFERENCE: &str = "Ljava/util/concurrent/atomic/AtomicReference;";
const GATK_EXCEPTION: &str = "org/broadinstitute/hellbender/exceptions/GATKException";

pub struct InputPreloadExecutorService {
    executor: GlobalRef,
    interval: GlobalRef,
}

pub fn initializeInputPreloadExecutorService(
    env: &mut JNIEnv,
    vcfInitializerThreads: i32,
    intervals: &[SimpleInterval],
) -> HtsResult<Option<InputPreloadExecutorService>> {
    if vcfInitializerThreads <= 1 {
        return Ok(None);
    }
    let [interval] = intervals else {
        log(env,OWNER,"warn","GenomicsDBImport cannot use multiple VCF reader threads for initialization when the number of intervals is greater than 1. Falling back to serial VCF reader initialization.")?;
        return Ok(None);
    };
    // The native caller may stay attached to the VM across many invocations.
    env.with_local_frame(32, |env| {
    const BUILDER:&str="org/broadinstitute/hellbender/relocated/com/google/common/util/concurrent/ThreadFactoryBuilder";
    let chr = env.new_string(interval.getContig())?;
    let target = env.new_object(
        "htsjdk/samtools/util/Interval",
        "(Ljava/lang/String;II)V",
        &[
            (&chr).into(),
            interval.getStart().into(),
            interval.getEnd().into(),
        ],
    )?;
    let builder = env.new_object(BUILDER, "()V", &[])?;
    let name = env.new_string("readerInitializer-thread-%d")?;
    env.call_method(
        &builder,
        "setNameFormat",
        format!("(Ljava/lang/String;)L{BUILDER};"),
        &[(&name).into()],
    )?;
    env.call_method(
        &builder,
        "setDaemon",
        format!("(Z)L{BUILDER};"),
        &[true.into()],
    )?;
    let factory = env
        .call_method(
            builder,
            "build",
            "()Ljava/util/concurrent/ThreadFactory;",
            &[],
        )?
        .l()?;
    let pool = env
        .call_static_method(
            "java/util/concurrent/Executors",
            "newFixedThreadPool",
            "(ILjava/util/concurrent/ThreadFactory;)Ljava/util/concurrent/ExecutorService;",
            &[vcfInitializerThreads.into(), (&factory).into()],
        )?
        .l()?;
    Ok(Some(InputPreloadExecutorService {
        executor: env.new_global_ref(pool)?,
        interval: env.new_global_ref(target)?,
    }))
    })
}

/// Called from GenomicsDBImport.onShutdown, including the exceptional path.
pub fn onShutdown(
    env: &mut JNIEnv,
    service: Option<&InputPreloadExecutorService>,
) -> HtsResult<()> {
    let Some(service) = service else {
        return Ok(());
    };
    let pending = if env.exception_check()? {
        let error = env.exception_occurred()?;
        env.exception_clear()?;
        Some(error)
    } else {
        None
    };
    // shutdownNow returns a List of unstarted tasks retaining their inputs,
    // callbacks and pool. Drop that local reference before restoring the error.
    let shutdown = env.with_local_frame(8, |env| -> HtsResult<()> {
        env.call_method(
            service.executor.as_obj(),
            "shutdownNow",
            "()Ljava/util/List;",
            &[],
        )?;
        Ok(())
    });
    if let Some(error) = pending {
        if env.exception_check()? {
            let suppressed = env.exception_occurred()?;
            env.exception_clear()?;
            env.call_method(
                &error,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&suppressed).into()],
            )?;
        }
        env.throw(error)?;
    }
    shutdown
}

fn couldNotRead(env: &mut JNIEnv, message: &str, cause: &JObject, location: Site) -> HtsResult<()> {
    let detail = env
        .call_method(cause, "getMessage", "()Ljava/lang/String;", &[])?
        .l()?;
    let reason = if detail.is_null() {
        let class = env.get_object_class(cause)?;
        text(env, &class, "getName")?
    } else {
        text(env, &detail, "toString")?
    };
    let full = env.new_string(format!(
        "Couldn't read file. Error was: {message} with exception: {reason}"
    ))?;
    let error = env.new_object(
        "org/broadinstitute/hellbender/exceptions/UserException$CouldNotReadInputFile",
        "(Ljava/lang/String;Ljava/lang/Throwable;)V",
        &[(&full).into(), cause.into()],
    )?;
    readerTrace(env, &error, location)?;
    env.throw(JThrowable::from(error))?;
    Ok(())
}

fn initializedQueryWrapper<'j>(
    env: &mut JNIEnv<'j>,
    reader: &JObject,
    interval: &JObject,
) -> HtsResult<JObject<'j>> {
    let chr = env
        .call_method(interval, "getContig", "()Ljava/lang/String;", &[])?
        .l()?;
    let start = env.call_method(interval, "getStart", "()I", &[])?.i()?;
    let end = env.call_method(interval, "getEnd", "()I", &[])?.i()?;
    let query = env
        .call_method(
            reader,
            "query",
            QUERY,
            &[(&chr).into(), start.into(), end.into()],
        )?
        .l()?;
    let state = env.new_object(
        "java/util/concurrent/atomic/AtomicReference",
        "(Ljava/lang/Object;)V",
        &[(&query).into()],
    )?;
    let wrapper = env.new_object(INITIALIZED, "(Ljava/lang/Object;)V", &[reader.into()])?;
    env.set_field(&wrapper, "interval", INTERVAL, interval.into())?;
    env.set_field(&wrapper, "query", REFERENCE, (&state).into())?;
    Ok(wrapper)
}

extern "system" fn initializeReader(mut env: JNIEnv, task: JObject) -> jobject {
    callback(&mut env, |env| {
        let this = delegate(env, &task)?;
        let key = env.get_field(&task, "sample", "Ljava/lang/String;")?.l()?;
        let paths = env.get_field(&task, "paths", "Ljava/util/Map;")?.l()?;
        let indices = env.get_field(&this, "indices", "Ljava/util/Map;")?.l()?;
        let path = pathFor(env, &paths, &key)?;
        let index = pathFor(env, &indices, &key)?;
        let prefetch = env.get_field(&this, "cloudPrefetchBuffer", "I")?.i()?;
        let index_prefetch = env.get_field(&this, "cloudIndexPrefetchBuffer", "I")?.i()?;
        let reader = getReaderFromPath(env, &path, &index, prefetch, index_prefetch)?;
        let interval = env.get_field(&this, "interval", INTERVAL)?.l()?;
        match initializedQueryWrapper(env, &reader, &interval) {
            Ok(wrapper) => Ok(wrapper.into_raw()),
            Err(err) => {
                if let Some(cause) = exception_if(env, "java/io/IOException")? {
                    let uri = env
                        .call_method(&path, "toUri", "()Ljava/net/URI;", &[])?
                        .l()?;
                    let name = text(env, &uri, "toString")?;
                    couldNotRead(
                        env, &format!("Couldn't read file: {name}"), &cause,
                        Site::new(OWNER, "lambda$getFeatureReadersInParallel$8", "GenomicsDBImport.java", 931),
                    )?;
                }
                Err(err)
            }
        }
    })
}

extern "system" fn initializedQuery(
    mut env: JNIEnv,
    this: JObject,
    chr: JObject,
    start: i32,
    end: i32,
) -> jobject {
    callback(&mut env, |env| {
        let contig = if chr.is_null() {
            None
        } else {
            Some(text(env, &chr, "toString")?)
        };
        let requested = match SimpleInterval::new(contig.as_deref(), start, end) {
            Ok(value) => value,
            Err(error) => {
                env.throw_new(error.class.replace('.', "/"), error.message)?;
                return Ok(std::ptr::null_mut());
            }
        };
        let interval = env.get_field(&this, "interval", INTERVAL)?.l()?;
        let contig = text(env, &interval, "getContig")?;
        let from = env.call_method(&interval, "getStart", "()I", &[])?.i()?;
        let to = env.call_method(&interval, "getEnd", "()I", &[])?.i()?;
        let expected =
            SimpleInterval::new(Some(&contig), from, to).map_err(|error| error.message)?;
        if requested != expected {
            env.throw_new(GATK_EXCEPTION,format!("Cannot call query with different interval, expected:{expected} queried with: {requested}"))?;
            return Ok(std::ptr::null_mut());
        }
        let slot = env.get_field(&this, "query", REFERENCE)?.l()?;
        let it = env
            .call_method(
                slot,
                "getAndSet",
                "(Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&JObject::null()).into()],
            )?
            .l()?;
        if it.is_null() {
            env.throw_new(GATK_EXCEPTION, "Cannot call query twice on this wrapper.")?;
        }
        Ok(it.into_raw())
    })
}
fn unsupported(env: &mut JNIEnv, method: &str) -> jobject {
    callback(env, |env| {
        env.throw_new("java/lang/UnsupportedOperationException",format!("{method}() not supported, this should not have been called and indicates an issue with GenomicsDB integration"))?;
        Ok(std::ptr::null_mut())
    })
}
extern "system" fn unsupportedIterator(mut env: JNIEnv, _this: JObject) -> jobject {
    unsupported(&mut env, "iterator")
}
extern "system" fn unsupportedNames(mut env: JNIEnv, _this: JObject) -> jobject {
    unsupported(&mut env, "getSequenceNames")
}

fn getFeatureReadersInParallel<'j>(
    env: &mut JNIEnv<'j>,
    this: &JObject,
    executor: &JObject,
    paths: &JObject,
    batchSize: i32,
    index: i32,
) -> HtsResult<JObject<'j>> {
    let readers = env.new_object("java/util/TreeMap", "()V", &[])?;
    log(env, OWNER, "info", "Starting batch input file preload")?;
    let futures = env.new_object("java/util/LinkedHashMap", "()V", &[])?;
    let names = sampleNames(env, paths)?;
    let count = env.call_method(paths, "size", "()I", &[])?.i()?;
    let range = index..count.min(index.wrapping_add(batchSize));
    // Submit the complete batch first. Observe errors in insertion order,
    // regardless of the order in which the worker threads complete.
    for i in range.clone() {
        env.with_local_frame(16, |env| -> HtsResult<()> {
            let sample = env
                .call_method(&names, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let task = env.new_object(PRELOAD_TASK, "(Ljava/lang/Object;)V", &[this.into()])?;
            env.set_field(&task, "paths", "Ljava/util/Map;", paths.into())?;
            env.set_field(&task, "sample", "Ljava/lang/String;", (&sample).into())?;
            let future = env
                .call_method(
                    executor,
                    "submit",
                    "(Ljava/util/concurrent/Callable;)Ljava/util/concurrent/Future;",
                    &[(&task).into()],
                )?
                .l()?;
            env.call_method(
                &futures,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&sample).into(), (&future).into()],
            )?;
            Ok(())
        })?;
    }
    for i in range {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let sample = env
                .call_method(&names, "get", "(I)Ljava/lang/Object;", &[i.into()])?
                .l()?;
            let future = env
                .call_method(
                    &futures,
                    "get",
                    "(Ljava/lang/Object;)Ljava/lang/Object;",
                    &[(&sample).into()],
                )?
                .l()?;
            let reader = match env.call_method(future, "get", "()Ljava/lang/Object;", &[]) {
                Ok(v) => v.l()?,
                Err(err) => {
                    for class in [
                        "java/lang/InterruptedException",
                        "java/util/concurrent/ExecutionException",
                    ] {
                        if let Some(cause) = exception_if(env, class)? {
                            let wait = |line| Site::new(
                                OWNER, "lambda$getFeatureReadersInParallel$9", "GenomicsDBImport.java", line,
                            );
                            readerTrace(env, &cause, wait(938))?;
                            couldNotRead(
                                env,
                                "Failure while waiting for FeatureReader to initialize ",
                                &cause,
                                wait(941),
                            )?;
                            break;
                        }
                    }
                    return Err(err.into());
                }
            };
            env.call_method(
                &readers,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&sample).into(), (&reader).into()],
            )?;
            Ok(())
        })?;
    }
    log(env, OWNER, "info", "Finished batch preload")?;
    Ok(readers)
}
