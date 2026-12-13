//! Log4j's original console configuration and the loggers used by the native tool.
use crate::reference_types::HtsResult;
use jni::{objects::JObject, JNIEnv};

pub(crate) fn initialize(env: &mut JNIEnv) -> HtsResult<()> {
    let input = env.byte_array_from_slice(include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/src/main/resources/log4j2.xml"
    )))?;
    let stream = env.new_object("java/io/ByteArrayInputStream", "([B)V", &[(&input).into()])?;
    let src = env.new_object(
        "org/apache/logging/log4j/core/config/ConfigurationSource",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?;
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let thread = env
        .call_static_method(
            "java/lang/Thread",
            "currentThread",
            "()Ljava/lang/Thread;",
            &[],
        )?
        .l()?;
    let previous = env
        .call_method(
            &thread,
            "getContextClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    if previous.is_null() {
        env.call_method(
            &thread,
            "setContextClassLoader",
            "(Ljava/lang/ClassLoader;)V",
            &[(&loader).into()],
        )?;
    }
    let ctx = env.call_static_method(
        "org/apache/logging/log4j/core/config/Configurator", "initialize",
        "(Ljava/lang/ClassLoader;Lorg/apache/logging/log4j/core/config/ConfigurationSource;)Lorg/apache/logging/log4j/core/LoggerContext;",
        &[(&loader).into(),(&src).into()],
    )?.l()?;
    let config = env
        .call_method(
            &ctx,
            "getConfiguration",
            "()Lorg/apache/logging/log4j/core/config/Configuration;",
            &[],
        )?
        .l()?;
    if env.is_instance_of(
        &config,
        "org/apache/logging/log4j/core/config/DefaultConfiguration",
    )? {
        // A prior library command may have initialized Log4j before this tool supplied
        // the original configuration. Configurator.initialize leaves a started context alone.
        let factory = env
            .call_static_method(
                "org/apache/logging/log4j/core/config/ConfigurationFactory",
                "getInstance",
                "()Lorg/apache/logging/log4j/core/config/ConfigurationFactory;",
                &[],
            )?
            .l()?;
        let selected = env.call_method(&factory, "getConfiguration",
            "(Lorg/apache/logging/log4j/core/LoggerContext;Lorg/apache/logging/log4j/core/config/ConfigurationSource;)Lorg/apache/logging/log4j/core/config/Configuration;",
            &[(&ctx).into(),(&src).into()],
        )?.l()?;
        env.call_method(
            &ctx,
            "start",
            "(Lorg/apache/logging/log4j/core/config/Configuration;)V",
            &[(&selected).into()],
        )?;
    }
    Ok(())
}
pub(crate) fn log(env: &mut JNIEnv, owner: &str, level: &str, message: &str) -> HtsResult<()> {
    env.with_local_frame(6, |env| {
        let logger = getLogger(env, owner)?;
        let msg = env.new_string(message)?;
        env.call_method(logger, level, "(Ljava/lang/String;)V", &[(&msg).into()])?;
        Ok(())
    })
}

#[allow(non_snake_case)]
pub(crate) fn getLogger<'j>(env: &mut JNIEnv<'j>, owner: &str) -> HtsResult<JObject<'j>> {
    let name = env.new_string(owner)?;
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let ctx = env
        .call_static_method(
            "org/apache/logging/log4j/LogManager",
            "getContext",
            "(Ljava/lang/ClassLoader;Z)Lorg/apache/logging/log4j/spi/LoggerContext;",
            &[(&loader).into(), false.into()],
        )?
        .l()?;
    let logger = env
        .call_method(
            &ctx,
            "getLogger",
            "(Ljava/lang/String;)Lorg/apache/logging/log4j/core/Logger;",
            &[(&name).into()],
        )?
        .l()?;
    Ok(logger)
}

/// Preserve the formatting of java.lang.String.format used by ProgressMeter.
#[allow(dead_code)] // Retained for walkers that consume formatted Rust text.
pub(crate) fn format(env: &mut JNIEnv, pattern: &str, args: &[&JObject]) -> HtsResult<String> {
    let rendered = formatJava(env, pattern, args)?;
    crate::reference_types::text(env, &rendered, "toString")
}

#[allow(non_snake_case)]
pub(crate) fn formatJava<'j>(
    env: &mut JNIEnv<'j>,
    pattern: &str,
    args: &[&JObject],
) -> HtsResult<jni::objects::JString<'j>> {
    let arr = env.new_object_array(args.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, o) in args.iter().enumerate() {
        env.set_object_array_element(&arr, i as i32, *o)?;
    }
    let fmt = env.new_string(pattern)?;
    let out = env
        .call_static_method(
            "java/lang/String",
            "format",
            "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
            &[(&fmt).into(), (&arr).into()],
        )?
        .l()?;
    Ok(out.into())
}

/// Propagate the requested Picard/HTSJDK level to the logging frameworks used by the release.
#[allow(non_snake_case)]
pub(crate) fn setLoggingLevel(env: &mut JNIEnv, level: &str) -> HtsResult<()> {
    let (log4j, jul, minlog) = match level {
        "ERROR" => ("ERROR", "SEVERE", "ERROR"),
        "" => ("", "", ""),
        "WARNING" => ("WARN", "WARNING", "WARN"),
        "INFO" => ("INFO", "INFO", "INFO"),
        "DEBUG" => ("DEBUG", "FINEST", "DEBUG"),
        _ => {
            return Err(crate::reference_types::Failure(
                3,
                format!("This log level is not implemented properly: {level}"),
            ))
        }
    };
    let hlevel = if level.is_empty() {
        JObject::null()
    } else {
        env.get_static_field(
            "htsjdk/samtools/util/Log$LogLevel",
            level,
            "Lhtsjdk/samtools/util/Log$LogLevel;",
        )?
        .l()?
    };
    env.call_static_method(
        "htsjdk/samtools/util/Log",
        "setGlobalLogLevel",
        "(Lhtsjdk/samtools/util/Log$LogLevel;)V",
        &[(&hlevel).into()],
    )?;
    let loader = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let ctx = env
        .call_static_method(
            "org/apache/logging/log4j/LogManager",
            "getContext",
            "(Ljava/lang/ClassLoader;Z)Lorg/apache/logging/log4j/spi/LoggerContext;",
            &[(&loader).into(), false.into()],
        )?
        .l()?;
    let config = env
        .call_method(
            &ctx,
            "getConfiguration",
            "()Lorg/apache/logging/log4j/core/config/Configuration;",
            &[],
        )?
        .l()?;
    let owner = env.new_string("org.broadinstitute.hellbender.utils.LoggingUtils")?;
    let logger = env
        .call_method(
            config,
            "getLoggerConfig",
            "(Ljava/lang/String;)Lorg/apache/logging/log4j/core/config/LoggerConfig;",
            &[(&owner).into()],
        )?
        .l()?;
    let mapped = if log4j.is_empty() {
        JObject::null()
    } else {
        env.get_static_field(
            "org/apache/logging/log4j/Level",
            log4j,
            "Lorg/apache/logging/log4j/Level;",
        )?
        .l()?
    };
    env.call_method(
        logger,
        "setLevel",
        "(Lorg/apache/logging/log4j/Level;)V",
        &[(&mapped).into()],
    )?;
    env.call_method(ctx, "updateLoggers", "()V", &[])?;
    let name = env.new_string("")?;
    let manager = env
        .call_static_method(
            "java/util/logging/LogManager",
            "getLogManager",
            "()Ljava/util/logging/LogManager;",
            &[],
        )?
        .l()?;
    let root = env
        .call_method(
            &manager,
            "getLogger",
            "(Ljava/lang/String;)Ljava/util/logging/Logger;",
            &[(&name).into()],
        )?
        .l()?;
    let handlers = jni::objects::JObjectArray::from(
        env.call_method(&root, "getHandlers", "()[Ljava/util/logging/Handler;", &[])?
            .l()?,
    );
    let mut console = JObject::null();
    for i in 0..env.get_array_length(&handlers)? {
        let h = env.get_object_array_element(&handlers, i)?;
        if env.is_instance_of(&h, "java/util/logging/ConsoleHandler")? {
            console = h;
            break;
        }
    }
    if console.is_null() {
        console = env.new_object("java/util/logging/ConsoleHandler", "()V", &[])?;
        env.call_method(
            root,
            "addHandler",
            "(Ljava/util/logging/Handler;)V",
            &[(&console).into()],
        )?;
    }
    let mapped = if jul.is_empty() {
        JObject::null()
    } else {
        env.get_static_field("java/util/logging/Level", jul, "Ljava/util/logging/Level;")?
            .l()?
    };
    env.call_method(
        console,
        "setLevel",
        "(Ljava/util/logging/Level;)V",
        &[(&mapped).into()],
    )?;
    env.call_static_method("com/esotericsoftware/minlog/Log", minlog, "()V", &[])?;
    Ok(())
}
