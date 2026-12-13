//! Local, HTTP(S), and Google Cloud NIO access for PrintReadsHeader.
//! GATK-owned provider configuration and selection live here. Third-party channels,
//! prefetching, request retries and the actual filesystem implementations run in the release JVM.
#![allow(non_snake_case)]
use crate::reference_types::{text, Failure, HtsResult};
use jni::{
    objects::{JClass, JObject, JValue},
    JNIEnv,
};

const CLOUD_CONFIG: &str = "com/google/cloud/storage/contrib/nio/CloudStorageConfiguration";
const GOOGLE_PROVIDER: &str = "com/google/cloud/storage/contrib/nio/CloudStorageFileSystemProvider";
const RETRY: &str = "com/google/api/gax/retrying/RetrySettings";
const HTTP_SETTINGS: &str = "org/broadinstitute/http/nio/HttpFileSystemProviderSettings";
const MAX_TIMEOUT: i32 = 120_000;

pub(crate) fn readPath<'j>(env: &mut JNIEnv<'j>, raw: &str) -> HtsResult<JObject<'j>> {
    let value = env.new_string(raw)?;
    let path = env.new_object(
        "htsjdk/io/HtsPath",
        "(Ljava/lang/String;)V",
        &[(&value).into()],
    )?;
    match text(env, &path, "getScheme")?.as_str() {
        "file" | "http" | "https" | "gs" => Ok(path),
        _ => Err(Failure(
            1,
            format!("Unsupported read-input scheme for {raw}"),
        )),
    }
}
fn isEligibleForPrefetching(env: &mut JNIEnv, path: &JObject) -> HtsResult<bool> {
    let uri = env
        .call_method(path, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    Ok(matches!(
        text(env, &uri, "getScheme")?.as_str(),
        "gs" | "http" | "https"
    ))
}
fn unreflect<'j>(
    env: &mut JNIEnv<'j>,
    owner: &str,
    method: &str,
    args: &[JClass],
) -> HtsResult<JObject<'j>> {
    let cls = env.find_class(owner)?;
    let name = env.new_string(method)?;
    let types = env.new_object_array(args.len() as i32, "java/lang/Class", JObject::null())?;
    for (i, arg) in args.iter().enumerate() {
        env.set_object_array_element(&types, i as i32, arg)?;
    }
    let method = env
        .call_method(
            &cls,
            "getMethod",
            "(Ljava/lang/String;[Ljava/lang/Class;)Ljava/lang/reflect/Method;",
            &[(&name).into(), (&types).into()],
        )?
        .l()?;
    let lookup = env
        .call_static_method(
            "java/lang/invoke/MethodHandles",
            "publicLookup",
            "()Ljava/lang/invoke/MethodHandles$Lookup;",
            &[],
        )?
        .l()?;
    Ok(env
        .call_method(
            &lookup,
            "unreflect",
            "(Ljava/lang/reflect/Method;)Ljava/lang/invoke/MethodHandle;",
            &[(&method).into()],
        )?
        .l()?)
}
fn function<'j>(env: &mut JNIEnv<'j>, class: &str, target: JObject) -> HtsResult<JObject<'j>> {
    let cls = env.find_class(class)?;
    Ok(env
        .call_static_method(
            "java/lang/invoke/MethodHandleProxies",
            "asInterfaceInstance",
            "(Ljava/lang/Class;Ljava/lang/invoke/MethodHandle;)Ljava/lang/Object;",
            &[(&cls).into(), (&target).into()],
        )?
        .l()?)
}
/// Represent the original bound Java functional interface through JDK method handles.
pub(crate) fn getPrefetchingWrapper<'j>(
    env: &mut JNIEnv<'j>,
    path: &JObject,
    buffer: i32,
) -> HtsResult<JObject<'j>> {
    if buffer <= 0 || !isEligibleForPrefetching(env, path)? {
        return Ok(env
            .call_static_method(
                "java/util/function/Function",
                "identity",
                "()Ljava/util/function/Function;",
                &[],
            )?
            .l()?);
    }
    let int = JClass::from(
        env.get_static_field("java/lang/Integer", "TYPE", "Ljava/lang/Class;")?
            .l()?,
    );
    let channel = env.find_class("java/nio/channels/SeekableByteChannel")?;
    let target = unreflect(
        env,
        "com/google/cloud/storage/contrib/nio/SeekableByteChannelPrefetcher",
        "addPrefetcher",
        &[int, channel],
    )?;
    let boxed = env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[buffer.into()],
        )?
        .l()?;
    let arg = env.new_object_array(1, "java/lang/Object", &boxed)?;
    let bound = env
        .call_static_method(
            "java/lang/invoke/MethodHandles",
            "insertArguments",
            "(Ljava/lang/invoke/MethodHandle;I[Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
            &[(&target).into(), 0.into(), (&arg).into()],
        )?
        .l()?;
    function(env, "java/util/function/Function", bound)
}
fn configure<'j>(
    env: &mut JNIEnv<'j>,
    builder: &JObject,
    owner: &str,
    method: &str,
    arg_sig: &str,
    arg: JValue,
) -> HtsResult<()> {
    env.call_method(builder, method, format!("({arg_sig})L{owner};"), &[arg])?;
    Ok(())
}
pub(crate) fn getCloudStorageConfiguration<'j>(
    env: &mut JNIEnv<'j>,
    max_reopens: i32,
    project: Option<&str>,
) -> HtsResult<JObject<'j>> {
    let cls = format!("{CLOUD_CONFIG}$Builder");
    let b = env
        .call_static_method(CLOUD_CONFIG, "builder", format!("()L{cls};"), &[])?
        .l()?;
    configure(env, &b, &cls, "maxChannelReopens", "I", max_reopens.into())?;
    if let Some(project) = project.filter(|s| !s.is_empty()) {
        configure(env, &b, &cls, "autoDetectRequesterPays", "Z", true.into())?;
        let name = env.new_string(project)?;
        configure(
            env,
            &b,
            &cls,
            "userProject",
            "Ljava/lang/String;",
            (&name).into(),
        )?;
    }
    configure(env, &b, &cls, "usePseudoDirectories", "Z", true.into())?;
    Ok(env
        .call_method(b, "build", format!("()L{CLOUD_CONFIG};"), &[])?
        .l()?)
}
fn setGenerousTimeouts<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    let transport = "com/google/cloud/http/HttpTransportOptions";
    let transport_b = format!("{transport}$Builder");
    let b = env
        .call_static_method(transport, "newBuilder", format!("()L{transport_b};"), &[])?
        .l()?;
    for method in ["setConnectTimeout", "setReadTimeout"] {
        configure(env, &b, &transport_b, method, "I", MAX_TIMEOUT.into())?;
    }
    let t = env
        .call_method(b, "build", format!("()L{transport};"), &[])?
        .l()?;
    let retry_b = format!("{RETRY}$Builder");
    let retry = env
        .call_static_method(RETRY, "newBuilder", format!("()L{retry_b};"), &[])?
        .l()?;
    configure(env, &retry, &retry_b, "setMaxAttempts", "I", 15.into())?;
    for (method, ms) in [
        ("setMaxRetryDelay", 256_000i64),
        ("setTotalTimeout", 4_000_000),
        ("setInitialRetryDelay", 1_000),
        ("setInitialRpcTimeout", 180_000),
        ("setMaxRpcTimeout", 180_000),
    ] {
        let dur = env
            .call_static_method(
                "org/threeten/bp/Duration",
                "ofMillis",
                "(J)Lorg/threeten/bp/Duration;",
                &[ms.into()],
            )?
            .l()?;
        configure(
            env,
            &retry,
            &retry_b,
            method,
            "Lorg/threeten/bp/Duration;",
            (&dur).into(),
        )?;
    }
    configure(
        env,
        &retry,
        &retry_b,
        "setRetryDelayMultiplier",
        "D",
        2.0.into(),
    )?;
    configure(
        env,
        &retry,
        &retry_b,
        "setRpcTimeoutMultiplier",
        "D",
        1.0.into(),
    )?;
    let r = env
        .call_method(retry, "build", format!("()L{RETRY};"), &[])?
        .l()?;
    let storage = "com/google/cloud/storage/StorageOptions";
    let opts = env
        .call_static_method(storage, "newBuilder", format!("()L{storage}$Builder;"), &[])?
        .l()?;
    configure(
        env,
        &opts,
        "com/google/cloud/ServiceOptions$Builder",
        "setTransportOptions",
        "Lcom/google/cloud/TransportOptions;",
        (&t).into(),
    )?;
    configure(
        env,
        &opts,
        "com/google/cloud/ServiceOptions$Builder",
        "setRetrySettings",
        &format!("L{RETRY};"),
        (&r).into(),
    )?;
    Ok(env
        .call_method(opts, "build", format!("()L{storage};"), &[])?
        .l()?)
}
fn setGlobalHttpNioDefaultOptions(env: &mut JNIEnv, max_retries: i32) -> HtsResult<()> {
    let handler = "org/broadinstitute/http/nio/RetryHandler";
    let codes = env
        .get_static_field(handler, "DEFAULT_RETRYABLE_HTTP_CODES", "Ljava/util/Set;")?
        .l()?;
    let exceptions = env
        .get_static_field(handler, "DEFAULT_RETRYABLE_EXCEPTIONS", "Ljava/util/Set;")?
        .l()?;
    let messages = env
        .get_static_field(handler, "DEFALT_RETRYABLE_MESSAGES", "Ljava/util/Set;")?
        .l()?;
    let empty = env
        .call_static_method(
            "java/util/Collections",
            "emptySet",
            "()Ljava/util/Set;",
            &[],
        )?
        .l()?;
    let object = env.find_class("java/lang/Object")?;
    let contains = unreflect(env, "java/util/Set", "contains", &[object])?;
    let bound = env
        .call_method(
            contains,
            "bindTo",
            "(Ljava/lang/Object;)Ljava/lang/invoke/MethodHandle;",
            &[(&empty).into()],
        )?
        .l()?;
    let never = function(env, "java/util/function/Predicate", bound)?;
    let retry=env.new_object(format!("{HTTP_SETTINGS}$RetrySettings"),"(ILjava/util/Collection;Ljava/util/Collection;Ljava/util/Collection;Ljava/util/function/Predicate;)V",&[max_retries.into(),(&codes).into(),(&exceptions).into(),(&messages).into(),(&never).into()])?;
    let dur = env
        .call_static_method(
            "java/time/Duration",
            "ofMillis",
            "(J)Ljava/time/Duration;",
            &[i64::from(MAX_TIMEOUT).into()],
        )?
        .l()?;
    let def = env
        .get_static_field(
            HTTP_SETTINGS,
            "DEFAULT_SETTINGS",
            format!("L{HTTP_SETTINGS};"),
        )?
        .l()?;
    let redirect = env
        .call_method(
            &def,
            "redirect",
            "()Ljava/net/http/HttpClient$Redirect;",
            &[],
        )?
        .l()?;
    let settings=env.new_object(HTTP_SETTINGS,format!("(Ljava/time/Duration;Ljava/net/http/HttpClient$Redirect;L{HTTP_SETTINGS}$RetrySettings;)V"),&[(&dur).into(),(&redirect).into(),(&retry).into()])?;
    env.call_static_method(
        "org/broadinstitute/http/nio/HttpFileSystemProvider",
        "setSettings",
        format!("(L{HTTP_SETTINGS};)V"),
        &[(&settings).into()],
    )?;
    Ok(())
}
pub(crate) fn setGlobalNIODefaultOptions(
    env: &mut JNIEnv,
    retries: i32,
    project: Option<&str>,
) -> HtsResult<()> {
    let conf = getCloudStorageConfiguration(env, retries, project)?;
    env.call_static_method(
        GOOGLE_PROVIDER,
        "setDefaultCloudStorageConfiguration",
        format!("(L{CLOUD_CONFIG};)V"),
        &[(&conf).into()],
    )?;
    let storage = setGenerousTimeouts(env)?;
    env.call_static_method(
        GOOGLE_PROVIDER,
        "setStorageOptions",
        "(Lcom/google/cloud/storage/StorageOptions;)V",
        &[(&storage).into()],
    )?;
    setGlobalHttpNioDefaultOptions(env, retries)
}

#[allow(non_snake_case)]
pub(crate) fn getPathOnGcs<'j>(env: &mut JNIEnv<'j>, value: &str) -> HtsResult<JObject<'j>> {
    let empty = env.new_object_array(0, "java/lang/String", JObject::null())?;
    // BucketUtils.getPathOnGcs splits the user's spelling, preserving trailing slashes.
    let parts: Vec<_> = value.split('/').collect();
    let Some(bucket) = parts.get(2) else {
        return Err(Failure(
            3,
            format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index 2 out of bounds for length {}",
                parts.len()
            ),
        ));
    };
    let bucket = env.new_string(bucket)?;
    let sub = env.new_string(parts[3..].join("/"))?;
    let fs = env
        .call_static_method(
            "com/google/cloud/storage/contrib/nio/CloudStorageFileSystem",
            "forBucket",
            "(Ljava/lang/String;)Lcom/google/cloud/storage/contrib/nio/CloudStorageFileSystem;",
            &[(&bucket).into()],
        )?
        .l()?;
    Ok(env
        .call_method(
            &fs,
            "getPath",
            "(Ljava/lang/String;[Ljava/lang/String;)Ljava/nio/file/Path;",
            &[(&sub).into(), (&empty).into()],
        )?
        .l()?)
}
