//! Parse GATK argument declarations with the original Barclay and jopt-simple implementations.
#![allow(non_snake_case)]
use crate::reference_types::{text, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
#[derive(Clone, Copy)]
pub(crate) enum Cardinality {
    Single,
    ManyRequired,
    ManyOptional,
}
pub(crate) struct Argument {
    pub name: &'static str,
    pub short: &'static str,
    pub kind: &'static str,
    pub cardinality: Cardinality,
}
/// CommandLineProgram.getCommandLineParser uses Barclay; the GATK argument
/// declarations live in Rust, so register their aliases on its own option parser.
/// Barclay retains its special arguments, tag table and loaded-argument-file set.
fn getCommandLineParser<'j>(
    env: &mut JNIEnv<'j>,
    fields: &[Argument],
) -> HtsResult<(JObject<'j>, JObject<'j>, JObject<'j>)> {
    let special = env.new_object(
        "org/broadinstitute/barclay/argparser/SpecialArgumentsCollection",
        "()V",
        &[],
    )?;
    let parser = env.new_object(
        "org/broadinstitute/barclay/argparser/CommandLineArgumentParser",
        "(Ljava/lang/Object;)V",
        &[(&special).into()],
    )?;
    let opts = env
        .call_method(
            &parser,
            "getOptionParser",
            "()Ljoptsimple/OptionParser;",
            &[],
        )?
        .l()?;
    let tags = env
        .call_method(
            &parser,
            "getTaggedArgumentParser",
            "()Lorg/broadinstitute/barclay/argparser/TaggedArgumentParser;",
            &[],
        )?
        .l()?;
    for field in fields {
        env.with_local_frame(12, |env| -> HtsResult<()> {
            let aliases = env.new_object("java/util/ArrayList", "()V", &[])?;
            for name in [field.short, field.name]
                .into_iter()
                .filter(|s| !s.is_empty())
            {
                let j = env.new_string(name)?;
                env.call_method(&aliases, "add", "(Ljava/lang/Object;)Z", &[(&j).into()])?;
            }
            let doc = env.new_string(field.name)?;
            let builder = env
                .call_method(
                    &opts,
                    "acceptsAll",
                    "(Ljava/util/List;Ljava/lang/String;)Ljoptsimple/OptionSpecBuilder;",
                    &[(&aliases).into(), (&doc).into()],
                )?
                .l()?;
            if field.kind == "Boolean" {
                let arg = env
                    .call_method(
                        &builder,
                        "withOptionalArg",
                        "()Ljoptsimple/ArgumentAcceptingOptionSpec;",
                        &[],
                    )?
                    .l()?;
                let converter = env.new_object(
                    "org/broadinstitute/barclay/argparser/StrictBooleanConverter",
                    "()V",
                    &[],
                )?;
                env.call_method(
                    &arg,
                    "withValuesConvertedBy",
                    "(Ljoptsimple/ValueConverter;)Ljoptsimple/ArgumentAcceptingOptionSpec;",
                    &[(&converter).into()],
                )?;
            } else {
                env.call_method(
                    &builder,
                    "withRequiredArg",
                    "()Ljoptsimple/ArgumentAcceptingOptionSpec;",
                    &[],
                )?;
            }
            Ok(())
        })?;
    }
    Ok((parser, opts, tags))
}

pub(crate) enum ParsedArguments {
    Help,
    Version,
    Values(Vec<(&'static Argument, Vec<String>)>),
}
fn strings(env: &mut JNIEnv, list: &JObject) -> HtsResult<Vec<String>> {
    let size = env.call_method(list, "size", "()I", &[])?.i()?;
    (0..size)
        .map(|idx| {
            env.with_local_frame(4, |env| {
                let v = env
                    .call_method(list, "get", "(I)Ljava/lang/Object;", &[idx.into()])?
                    .l()?;
                text(env, &v, "toString")
            })
        })
        .collect()
}
fn flag_set(env: &mut JNIEnv, parser: &JObject, options: &JObject, name: &str) -> HtsResult<bool> {
    let key = env.new_string(name)?;
    Ok(env
        .call_method(
            parser,
            "isSpecialFlagSet",
            "(Ljoptsimple/OptionSet;Ljava/lang/String;)Z",
            &[options.into(), (&key).into()],
        )?
        .z()?)
}
pub(crate) fn alias(field: &Argument) -> String {
    if field.short.is_empty() {
        field.name.into()
    } else {
        format!("{}/{}", field.short, field.name)
    }
}
/// Barclay resolves tagged GATKPath arguments before the counting tools access their paths.
fn resolveTag(
    env: &mut JNIEnv,
    tags: &JObject,
    field: &Argument,
    value: &str,
) -> HtsResult<String> {
    let key = env.new_string(value)?;
    let pair = env
        .call_method(
            tags,
            "getTaggedOptionForSurrogate",
            "(Ljava/lang/String;)Lorg/apache/commons/lang3/tuple/Pair;",
            &[(&key).into()],
        )?
        .l()?;
    if pair.is_null() {
        return Ok(value.into());
    }
    let tag = env
        .call_method(&pair, "getLeft", "()Ljava/lang/Object;", &[])?
        .l()?;
    if field.kind != "GATKPath" {
        return Err(Failure(
            1,
            format!(
                "The argument: \"{}/{}\" does not accept tags: \"{}\"",
                field.short,
                field.name,
                text(env, &tag, "toString")?
            ),
        ));
    }
    let name = env.new_string(field.name)?;
    env.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument","of","(Ljava/lang/String;Ljava/lang/String;)Lorg/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument;",&[(&name).into(),(&tag).into()])?;
    let raw = env
        .call_method(&pair, "getRight", "()Ljava/lang/Object;", &[])?
        .l()?;
    text(env, &raw, "toString")
}

enum ParseStep {
    Ready(ParsedArguments),
    Expand(Vec<String>),
}

fn field_values(
    env: &mut JNIEnv,
    set: &JObject,
    tags: &JObject,
    field: &Argument,
) -> HtsResult<Option<Vec<String>>> {
    let key = env.new_string(field.name)?;
    if !env
        .call_method(set, "has", "(Ljava/lang/String;)Z", &[(&key).into()])?
        .z()?
    {
        return Ok(None);
    }
    let list = env
        .call_method(
            set,
            "valuesOf",
            "(Ljava/lang/String;)Ljava/util/List;",
            &[(&key).into()],
        )?
        .l()?;
    let orig = strings(env, &list)?;
    let multi = matches!(
        field.cardinality,
        Cardinality::ManyRequired | Cardinality::ManyOptional
    );
    if !multi && orig.len() > 1 {
        return Err(Failure(
            1,
            format!(
                "Illegal argument value: Argument '{}' cannot be specified more than once.",
                alias(field)
            ),
        ));
    }
    let mut applied = Vec::new();
    if orig.is_empty() && field.kind == "Boolean" {
        applied.push("true".into());
    }
    for (idx, value) in orig.iter().enumerate() {
        if value == "null" {
            if multi && idx > 0 {
                let cls =
                    env.find_class("org/broadinstitute/barclay/argparser/NamedArgumentDefinition")?;
                let logger = env
                    .call_static_method(
                        "org/apache/logging/log4j/LogManager",
                        "getLogger",
                        "(Ljava/lang/Class;)Lorg/apache/logging/log4j/Logger;",
                        &[(&cls).into()],
                    )?
                    .l()?;
                let msg=env.new_string(format!("A \"null\" value was detected for an option after values for that option were already set. Clobbering previously set values for this option: {}.",alias(field)))?;
                env.call_method(logger, "warn", "(Ljava/lang/String;)V", &[(&msg).into()])?;
            }
            if matches!(field.cardinality, Cardinality::ManyRequired) {
                return Err(Failure(
                    1,
                    format!("Non \"null\" value must be provided for '{}'", alias(field)),
                ));
            }
            if matches!(field.kind, "Boolean" | "Integer" | "Double") {
                return Err(Failure(
                    1,
                    format!(
                        "Illegal argument value: Argument '{}' is not a nullable argument type.",
                        alias(field)
                    ),
                ));
            }
            applied.clear();
            continue;
        }
        let v = env.with_local_frame(12, |env| resolveTag(env, tags, field, value))?;
        applied.push(v);
    }
    Ok(Some(applied))
}

fn parse_once(
    env: &mut JNIEnv,
    parser: &JObject,
    options: &JObject,
    tags: &JObject,
    fields: &'static [Argument],
    raw: &[String],
) -> HtsResult<ParseStep> {
    let count = i32::try_from(raw.len())
        .map_err(|_| Failure(3, "Argument array exceeds JVM limit".into()))?;
    let array = env.new_object_array(count, "java/lang/String", JObject::null())?;
    for (i, s) in raw.iter().enumerate() {
        let string = env.new_string(s)?;
        env.set_object_array_element(&array, i as i32, &string)?;
        env.delete_local_ref(string)?;
    }
    let tokens = env
        .call_method(
            tags,
            "preprocessTaggedOptions",
            "([Ljava/lang/String;)[Ljava/lang/String;",
            &[(&array).into()],
        )?
        .l()?;
    let set = env
        .call_method(
            options,
            "parse",
            "([Ljava/lang/String;)Ljoptsimple/OptionSet;",
            &[(&tokens).into()],
        )?
        .l()?;
    if flag_set(env, parser, &set, "help")? {
        return Ok(ParseStep::Ready(ParsedArguments::Help));
    }
    if flag_set(env, parser, &set, "version")? {
        return Ok(ParseStep::Ready(ParsedArguments::Version));
    }
    let special = env.new_string("arguments_file")?;
    if env
        .call_method(&set, "has", "(Ljava/lang/String;)Z", &[(&special).into()])?
        .z()?
    {
        let list = env
            .call_method(
                parser,
                "expandFromArgumentFile",
                "(Ljoptsimple/OptionSet;)Ljava/util/List;",
                &[(&set).into()],
            )?
            .l()?;
        let additions = strings(env, &list)?;
        if !additions.is_empty() {
            env.call_method(tags, "resetTagSurrogates", "()V", &[])?;
            return Ok(ParseStep::Expand(additions));
        }
    }
    let mut values = Vec::new();
    for field in fields {
        if let Some(applied) =
            env.with_local_frame(16, |env| field_values(env, &set, tags, field))?
        {
            values.push((field, applied));
        }
    }
    let extra = env
        .call_method(&set, "nonOptionArguments", "()Ljava/util/List;", &[])?
        .l()?;
    let positional = strings(env, &extra)?;
    if !positional.is_empty() {
        return Err(Failure(1,format!("Illegal argument value: Positional arguments were provided ',{}}}' but no positional argument is defined for this tool.",positional.join("{"))));
    }
    Ok(ParseStep::Ready(ParsedArguments::Values(values)))
}

pub(crate) fn parseArgs(
    env: &mut JNIEnv,
    fields: &'static [Argument],
    args: &[impl AsRef<std::ffi::OsStr>],
) -> HtsResult<ParsedArguments> {
    let (parser, options, tags) = getCommandLineParser(env, fields)?;
    // The Unix Java launcher decodes each argv byte string using its platform charset.
    #[cfg(unix)]
    let mut raw: Vec<String> = args
        .iter()
        .map(|arg| {
            env.with_local_frame(6, |env| -> HtsResult<String> {
                use std::os::unix::ffi::OsStrExt;
                let bytes = env.byte_array_from_slice(arg.as_ref().as_bytes())?;
                let value = env
                    .call_static_method(
                        "sun/launcher/LauncherHelper",
                        "makePlatformString",
                        "(Z[B)Ljava/lang/String;",
                        &[true.into(), (&bytes).into()],
                    )?
                    .l()?;
                text(env, &value, "toString")
            })
        })
        .collect::<HtsResult<_>>()?;
    #[cfg(not(unix))]
    let mut raw: Vec<String> = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or_else(|| Failure(1, "Invalid command-line argument encoding".into()))
        })
        .collect::<HtsResult<_>>()?;
    loop {
        let next = env.with_local_frame(64, |env| {
            parse_once(env, &parser, &options, &tags, fields, &raw)
        });
        match next {
            Ok(ParseStep::Ready(ready)) => return Ok(ready),
            Ok(ParseStep::Expand(mut extra)) => {
                extra.extend(raw);
                raw = extra;
            }
            Err(err) => return Err(commandLineException(env, err)),
        }
    }
}
pub(crate) fn commandLineException(env: &mut JNIEnv, error: Failure) -> Failure {
    if let Ok(true) = env.exception_check() {
        if let Ok(exception) = env.exception_occurred() {
            if env.exception_clear().is_ok() {
                let known = [
                    "org/broadinstitute/barclay/argparser/CommandLineException",
                    "joptsimple/OptionException",
                ]
                .into_iter()
                .any(|class| env.is_instance_of(&exception, class).unwrap_or(false));
                if known {
                    if let Ok(message) = text(env, &exception, "getMessage") {
                        return Failure(1, message);
                    }
                }
                if let Ok(message) = text(env, &exception, "toString") {
                    return Failure(3, message);
                }
            }
        }
    }
    error
}

pub(crate) fn printDecoratedUserException(message: &str) -> String {
    let stars = "***********************************************************************";
    format!("{stars}\n\nA USER ERROR has occurred: {message}\n\n{stars}\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.")
}

pub(crate) fn print_usage(env: &mut JNIEnv, tool: &str, kind: &str) -> HtsResult<()> {
    use jni::objects::JByteArray;
    use std::io::Write;
    let name = env.new_string(format!("rugatk/usage/{tool}.{kind}"))?;
    let resource = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getSystemResourceAsStream",
            "(Ljava/lang/String;)Ljava/io/InputStream;",
            &[(&name).into()],
        )?
        .l()?;
    if resource.is_null() {
        return Err(Failure(3, format!("Missing release usage for {tool}")));
    }
    let bytes = env
        .call_method(&resource, "readAllBytes", "()[B", &[])?
        .l()?;
    env.call_method(resource, "close", "()V", &[])?;
    let data = env.convert_byte_array(JByteArray::from(bytes))?;
    std::io::stderr()
        .lock()
        .write_all(&data)
        .map_err(|e| Failure(3, e.to_string()))
}
pub(crate) fn report(
    env: &mut JNIEnv,
    tool: &str,
    failure: Failure,
    include_conditional: bool,
) -> std::process::ExitCode {
    let Failure(code, message) = crate::reference_types::pending(env, failure);
    if code == 1 {
        let usage = if include_conditional { "help" } else { "usage" };
        if let Err(Failure(_, err)) = print_usage(env, tool, usage) {
            eprintln!("{err}");
        }
        if include_conditional {
            eprintln!();
        }
    }
    let message = if matches!(code, 1 | 2) {
        printDecoratedUserException(&message)
    } else {
        message
    };
    // Use the same PrintStream encoding as the original launcher.
    let mut write = || -> HtsResult<()> {
        let err = env
            .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
            .l()?;
        let line = env.new_string(&message)?;
        env.call_method(err, "println", "(Ljava/lang/String;)V", &[(&line).into()])?;
        Ok(())
    };
    if write().is_err() {
        eprintln!("{message}");
    }
    std::process::ExitCode::from(code)
}
