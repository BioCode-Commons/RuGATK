//! Scalar-argument transport for GATK experimental tools. Barclay's released methods
//! expand files, assign fields and validate the parsed option set. Only the GATK-owned
//! path tag boundary and the per-tool field declarations are supplied by Rust.
use crate::command_line_program::{self as program, Argument, Cardinality, ParsedArguments};
use crate::java_stack_trace::{diagnostic, AtJavaSite, Site};
use crate::reference_types::{exception_if, text, Failure, HtsResult};
use jni::{
    objects::{JClass, JObject, JThrowable},
    JNIEnv,
};

fn put(env: &mut JNIEnv, map: &JObject, key: &str, value: &JObject) -> HtsResult<()> {
    let key = env.new_string(key)?;
    env.call_method(
        map,
        "put",
        "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
        &[(&key).into(), value.into()],
    )?;
    Ok(())
}

/// HTSJDK declares its LogLevel-typed field on Log itself. Isolate this copy of the
/// original class so reflection can populate the field without changing application logging.
fn detached_log<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JClass<'j>> {
    let original = env.find_class("htsjdk/samtools/util/Log")?;
    let domain = env
        .call_method(
            original,
            "getProtectionDomain",
            "()Ljava/security/ProtectionDomain;",
            &[],
        )?
        .l()?;
    let source = env
        .call_method(domain, "getCodeSource", "()Ljava/security/CodeSource;", &[])?
        .l()?;
    let url = env
        .call_method(source, "getLocation", "()Ljava/net/URL;", &[])?
        .l()?;
    let urls = env.new_object_array(1, "java/net/URL", url)?;
    let platform = env
        .call_static_method(
            "java/lang/ClassLoader",
            "getPlatformClassLoader",
            "()Ljava/lang/ClassLoader;",
            &[],
        )?
        .l()?;
    let loader = env.new_object(
        "java/net/URLClassLoader",
        "([Ljava/net/URL;Ljava/lang/ClassLoader;)V",
        &[(&urls).into(), (&platform).into()],
    )?;
    let class = |env: &mut JNIEnv<'j>, name: &str| -> HtsResult<JObject<'j>> {
        let name = env.new_string(name)?;
        Ok(env
            .call_static_method(
                "java/lang/Class",
                "forName",
                "(Ljava/lang/String;ZLjava/lang/ClassLoader;)Ljava/lang/Class;",
                &[(&name).into(), true.into(), (&loader).into()],
            )?
            .l()?)
    };
    let loaded = class(env, "htsjdk.samtools.util.Log")?;
    class(env, "htsjdk.samtools.util.Log$LogLevel")?;
    env.call_method(loader, "close", "()V", &[])?;
    Ok(loaded.into())
}

/// Make a detached, mutable field for Barclay to populate. The objects are per invocation,
/// so validation cannot change actual tool state. Java 17's annotation implementation fills
/// unspecified values from the loaded upstream @Argument type.
fn register(env: &mut JNIEnv, parser: &JObject, arg: &Argument) -> HtsResult<()> {
    let class = env.find_class("org/broadinstitute/barclay/argparser/Argument")?;
    let annotation_type = env
        .call_static_method(
            "sun/reflect/annotation/AnnotationType",
            "getInstance",
            "(Ljava/lang/Class;)Lsun/reflect/annotation/AnnotationType;",
            &[(&class).into()],
        )?
        .l()?;
    let defaults = env
        .call_method(annotation_type, "memberDefaults", "()Ljava/util/Map;", &[])?
        .l()?;
    let values = env.new_object(
        "java/util/HashMap",
        "(Ljava/util/Map;)V",
        &[(&defaults).into()],
    )?;
    for (key, value) in [
        ("fullName", arg.name),
        ("shortName", arg.short),
        ("doc", arg.doc),
    ] {
        let v = env.new_string(value)?;
        put(env, &values, key, &v)?;
    }
    let optional = !matches!(arg.cardinality, Cardinality::Required);
    let flag = env
        .call_static_method(
            "java/lang/Boolean",
            "valueOf",
            "(Z)Ljava/lang/Boolean;",
            &[optional.into()],
        )?
        .l()?;
    put(env, &values, "optional", &flag)?;
    let annotation = env
        .call_static_method(
            "sun/reflect/annotation/AnnotationParser",
            "annotationForMap",
            "(Ljava/lang/Class;Ljava/util/Map;)Ljava/lang/annotation/Annotation;",
            &[(&class).into(), (&values).into()],
        )?
        .l()?;
    let (holder, class_name) = match arg.kind {
        "Long" => ("org/apache/commons/lang3/mutable/MutableLong", "value"),
        "Integer" => ("org/apache/commons/lang3/mutable/MutableInt", "value"),
        "Boolean" => (
            "org/broadinstitute/barclay/argparser/SpecialArgumentsCollection",
            "HELP",
        ),
        _ => ("java/io/StreamTokenizer", "sval"),
    };
    let (holder, class_name) = if arg.kind == "LogLevel" {
        (detached_log(env)?, "globalLogLevel")
    } else {
        (env.find_class(holder)?, class_name)
    };
    let obj = env.alloc_object(&holder)?;
    let name = env.new_string(class_name)?;
    let field = env
        .call_method(
            &holder,
            "getDeclaredField",
            "(Ljava/lang/String;)Ljava/lang/reflect/Field;",
            &[(&name).into()],
        )?
        .l()?;
    env.call_method(parser,"handleArgumentAnnotation",
        "(Lorg/broadinstitute/barclay/argparser/Argument;Ljava/lang/Object;Ljava/lang/reflect/Field;Lorg/broadinstitute/barclay/argparser/CommandLinePluginDescriptor;)V",
        &[(&annotation).into(),(&obj).into(),(&field).into(),(&JObject::null()).into()])?;
    Ok(())
}

const ARG_PARSER: &str = "org.broadinstitute.barclay.argparser.CommandLineArgumentParser";
fn parse_site(line: i32) -> Site {
    Site::new(
        ARG_PARSER,
        "parseArguments",
        "CommandLineArgumentParser.java",
        line,
    )
}

fn string_array<'j>(
    env: &mut JNIEnv<'j>,
    args: &[String],
) -> HtsResult<jni::objects::JObjectArray<'j>> {
    let count = i32::try_from(args.len())
        .map_err(|_| Failure(3, "Argument array exceeds JVM limit".into()))?;
    let array = env.new_object_array(count, "java/lang/String", JObject::null())?;
    for (i, arg) in args.iter().enumerate() {
        let word = env.new_string(arg)?;
        env.set_object_array_element(&array, i as i32, &word)?;
        env.delete_local_ref(word)?;
    }
    Ok(array)
}

// Native GATKPath consumes tags. Barclay's original parser table retains each raw path.
// After validating native path tags, the carrier field receives the path string.
fn bind_path_tags(
    env: &mut JNIEnv,
    tags: &JObject,
    options: &JObject,
    fields: &[Argument],
) -> HtsResult<()> {
    for field in fields.iter().filter(|f| f.kind == "GATKPath") {
        let name = env.new_string(field.name)?;
        let values = env
            .call_method(
                options,
                "valuesOf",
                "(Ljava/lang/String;)Ljava/util/List;",
                &[(&name).into()],
            )?
            .l()?;
        for key in program::strings(env, &values)? {
            let key = env.new_string(key)?;
            let pair = env
                .call_method(
                    tags,
                    "getTaggedOptionForSurrogate",
                    "(Ljava/lang/String;)Lorg/apache/commons/lang3/tuple/Pair;",
                    &[(&key).into()],
                )?
                .l()?;
            if pair.is_null() {
                continue;
            }
            let tag = env
                .call_method(&pair, "getLeft", "()Ljava/lang/Object;", &[])?
                .l()?;
            let raw = env
                .call_method(&pair, "getRight", "()Ljava/lang/Object;", &[])?
                .l()?;
            env.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument","of",
                "(Ljava/lang/String;Ljava/lang/String;)Lorg/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument;",
                &[(&name).into(),(&tag).into()])?;
            let pair = env
                .call_static_method(
                    "org/apache/commons/lang3/tuple/Pair",
                    "of",
                    "(Ljava/lang/Object;Ljava/lang/Object;)Lorg/apache/commons/lang3/tuple/Pair;",
                    &[(&JObject::null()).into(), (&raw).into()],
                )?
                .l()?;
            let map = env
                .get_field(tags, "tagSurrogates", "Ljava/util/Map;")?
                .l()?;
            env.call_method(
                map,
                "put",
                "(Ljava/lang/Object;Ljava/lang/Object;)Ljava/lang/Object;",
                &[(&key).into(), (&pair).into()],
            )?;
        }
    }
    Ok(())
}

enum Step<'a> {
    Expanded(Vec<String>),
    Finished(ParsedArguments<'a>),
}

fn step<'a>(
    env: &mut JNIEnv,
    parser: &JObject,
    tags: &JObject,
    fields: &'a [Argument],
    args: &[String],
) -> HtsResult<Step<'a>> {
    let array = string_array(env, args)?;
    let jopt = env
        .call_method(
            parser,
            "getOptionParser",
            "()Ljoptsimple/OptionParser;",
            &[],
        )?
        .l()?;
    let tokens = env
        .call_method(
            tags,
            "preprocessTaggedOptions",
            "([Ljava/lang/String;)[Ljava/lang/String;",
            &[(&array).into()],
        )
        .at(env, parse_site(147))?
        .l()?;
    let options = match env.call_method(
        jopt,
        "parse",
        "([Ljava/lang/String;)Ljoptsimple/OptionSet;",
        &[(&tokens).into()],
    ) {
        Ok(v) => v.l()?,
        Err(e) => {
            let Some(exc) = exception_if(env, "joptsimple/OptionException")? else {
                return Err(e.into());
            };
            let message = text(env, &exc, "getMessage")?;
            env.throw_new(
                "org/broadinstitute/barclay/argparser/CommandLineException",
                message,
            )?;
            return Err(parse_site(149).propagates(env, e));
        }
    };
    if program::flag_set(env, parser, &options, "help")? {
        return Ok(Step::Finished(ParsedArguments::Help));
    }
    if program::flag_set(env, parser, &options, "version")? {
        return Ok(Step::Finished(ParsedArguments::Version));
    }
    let arg_file = env.new_string("arguments_file")?;
    if env
        .call_method(
            &options,
            "has",
            "(Ljava/lang/String;)Z",
            &[(&arg_file).into()],
        )?
        .z()?
    {
        let expanded = env
            .call_method(
                parser,
                "expandFromArgumentFile",
                "(Ljoptsimple/OptionSet;)Ljava/util/List;",
                &[(&options).into()],
            )
            .at(env, parse_site(161))?
            .l()?;
        let more = program::strings(env, &expanded)?;
        if !more.is_empty() {
            env.call_method(tags, "resetTagSurrogates", "()V", &[])?;
            return Ok(Step::Expanded(more));
        }
    }
    bind_path_tags(env, tags, &options, fields)?;
    let stderr = env
        .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
        .l()?;
    env.call_method(
        parser,
        "propagateParsedValues",
        "(Ljoptsimple/OptionSet;Ljava/io/PrintStream;)Z",
        &[(&options).into(), (&stderr).into()],
    )
    .at(env, parse_site(170))?;
    let mut ready = Vec::new();
    for field in fields {
        let applied=env.with_local_frame(12,|env|->HtsResult<Option<Vec<String>>> {
            let name=env.new_string(field.name)?;
            let arg=env.call_method(parser,"getNamedArgumentDefinitionByAlias",
                "(Ljava/lang/String;)Lorg/broadinstitute/barclay/argparser/NamedArgumentDefinition;",&[(&name).into()])?.l()?;
            if !env.call_method(&arg,"getHasBeenSet","()Z",&[])?.z()? { return Ok(None); }
            let value=env.call_method(arg,"getArgumentValue","()Ljava/lang/Object;",&[])?.l()?;
            Ok(Some(if value.is_null(){Vec::new()}else{vec![text(env,&value,"toString")?]}))
        })?;
        if let Some(values) = applied {
            ready.push((field, values));
        }
    }
    Ok(Step::Finished(ParsedArguments::Values(ready, Default::default())))
}

pub(crate) fn parse<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    mut args: Vec<String>,
) -> HtsResult<ParsedArguments<'a>> {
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
    for field in fields {
        env.with_local_frame(32, |env| register(env, &parser, field))?;
    }
    let tags = env
        .call_method(
            &parser,
            "getTaggedArgumentParser",
            "()Lorg/broadinstitute/barclay/argparser/TaggedArgumentParser;",
            &[],
        )?
        .l()?;
    let mut depth = 0;
    loop {
        match env.with_local_frame(48, |env| step(env, &parser, &tags, fields, &args)) {
            Ok(Step::Finished(values)) => return Ok(values),
            Ok(Step::Expanded(mut more)) => {
                more.extend(args);
                args = more;
                depth += 1;
            }
            Err(e) => {
                let Some(cause) = exception_if(
                    env,
                    "org/broadinstitute/barclay/argparser/CommandLineException",
                )?
                else {
                    return Err(e);
                };
                let message = text(env, &cause, "getMessage")?;
                env.throw(JThrowable::from(cause))?;
                const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
                const MAIN: &str = "org.broadinstitute.hellbender.Main";
                let mut frames = vec![parse_site(167); depth];
                frames.extend([
                    Site::new(PROGRAM, "parseArgs", "CommandLineProgram.java", 244),
                    Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 218),
                    Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
                    Site::new(MAIN, "mainEntry", "Main.java", 209),
                    Site::new(MAIN, "main", "Main.java", 306),
                ]);
                let trace = diagnostic(env, Failure(1, message.clone()), &frames);
                return Err(crate::reference_types::DetailedFailure(1, message, Some(trace.1)));
            }
        }
    }
}
