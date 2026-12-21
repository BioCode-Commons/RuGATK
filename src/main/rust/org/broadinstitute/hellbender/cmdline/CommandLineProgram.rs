//! Shared GATK command-line parsing, runtime initialization and logging.
#![allow(non_snake_case)]
use crate::reference_types::HtsResult;
use crate::standard_argument_definitions as arg;
use jni::JNIEnv;

pub(crate) enum ToolStatus {
    Beta,
    Experimental,
}

fn getToolStatusWarning(name: &str, status: ToolStatus, useTerminalColor: bool) -> String {
    let (red, reset) = if useTerminalColor {
        ("\x1b[1m\x1b[31m", "\x1b[0m")
    } else {
        ("", "")
    };
    let edge = "!".repeat(60);
    let description = match status {
        ToolStatus::Beta => "a BETA tool and is not yet ready for use in production",
        ToolStatus::Experimental => "an EXPERIMENTAL tool and should not be used for production",
    };
    format!("\n\n{red}   {edge}\n\n   Warning: {name} is {description}\n\n   {edge}{reset}\n\n")
}

pub(crate) fn warnOnToolStatus(
    env: &mut JNIEnv,
    owner: &str,
    name: &str,
    status: ToolStatus,
) -> HtsResult<()> {
    let warning = getToolStatusWarning(name, status, true);
    crate::logging_utils::log(env, owner, "warn", &warning)
}

pub(crate) fn instanceMainPostParseArgs(
    env: &mut JNIEnv,
    owner: &str,
    tmp_dir: Option<&str>,
    use_jdk_deflater: bool,
    use_jdk_inflater: bool,
) -> HtsResult<()> {
    initializeTmpDir(env, owner, tmp_dir)?;
    if !use_jdk_deflater {
        let factory =
            env.new_object("com/intel/gkl/compression/IntelDeflaterFactory", "()V", &[])?;
        env.call_static_method(
            "htsjdk/samtools/util/BlockCompressedOutputStream",
            "setDefaultDeflaterFactory",
            "(Lhtsjdk/samtools/util/zip/DeflaterFactory;)V",
            &[(&factory).into()],
        )?;
    }
    if !use_jdk_inflater {
        let factory =
            env.new_object("com/intel/gkl/compression/IntelInflaterFactory", "()V", &[])?;
        env.call_static_method(
            "htsjdk/samtools/util/BlockGunzipper",
            "setDefaultInflaterFactory",
            "(Lhtsjdk/samtools/util/zip/InflaterFactory;)V",
            &[(&factory).into()],
        )?;
    }
    Ok(())
}

use crate::reference_types::{text, Failure};
use jni::objects::{JObject, JValue};
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub(crate) struct ReadFilterField {
    pub owner: Option<&'static str>,
    pub member: &'static str,
    pub default_value: &'static str,
    pub collection: bool,
    pub primitive: bool,
    pub optional: bool,
    pub expand: bool,
    pub advanced: bool,
    pub mutex: &'static [&'static str],
    pub allowed: &'static [&'static str],
}
#[derive(Clone, Copy)]
pub(crate) enum Cardinality {
    Verbosity,
    ReleaseDefault(&'static str),
    ReadFilter(ReadFilterField),
    Required,
    ManyRequired,
    SetRule,
    MergeRule,
    Zero,
    TenSeconds,
    Optional,
    ManyOptional,
    Bool,
    BoolTrue,
    CramVersion,
    Stringency,
}
#[derive(Clone, Copy)]
pub(crate) struct Argument {
    pub name: &'static str,
    pub short: &'static str,
    pub kind: &'static str,
    pub cardinality: Cardinality,
    pub doc: &'static str,
}

fn render(
    env: &mut JNIEnv,
    formatter: &JObject,
    default_filter: &str,
    config: &crate::gatk_config::GATKConfig,
    field: &Argument,
    fields: &[Argument],
) -> HtsResult<String> {
    let mut label = format!("--{}", field.name);
    if !field.short.is_empty() && field.short != field.name {
        label.push_str(",-");
        label.push_str(field.short);
    }
    label.push_str(&format!(" <{}>", field.kind));
    let n = label.len();
    if n > 30 {
        label.push('\n');
        label.push_str(&" ".repeat(30));
    } else {
        label.push_str(&" ".repeat(30 - n));
    }
    let mut raw = format!("{}  ", field.doc);
    let mut meta_text = String::new();
    raw.push_str(match field.cardinality {
        Cardinality::ReleaseDefault(value) => {
            let key = match field.name {
                "cloud-prefetch-buffer" => Some("cloudPrefetchBuffer"),
                "cloud-index-prefetch-buffer" => Some("cloudIndexPrefetchBuffer"),
                arg::NIO_MAX_REOPENS_LONG_NAME => Some("gcsMaxRetries"),
                arg::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME => Some("gcsProjectForRequesterPays"),
                _ => None,
            };
            meta_text = format!("Default value: {}. ", key.map_or(value, |k| config.get(k)));
            &meta_text
        }
        Cardinality::ReadFilter(meta) => {
            if meta.collection {
                meta_text.push_str(if meta.optional {
                    "This argument may be specified 0 or more times. "
                } else {
                    "This argument must be specified at least once. "
                });
            }
            if meta.optional {
                meta_text.push_str(&format!("Default value: {}. ", meta.default_value));
            } else {
                meta_text.push_str("Required. ");
            }
            let discovered = config.discoveredReadFilters();
            let allowed: &[&str] = match field.name {
                "read-filter" => &discovered,
                "disable-read-filter" => &[default_filter],
                _ if field.kind == "Boolean" => &["true", "false"],
                _ => meta.allowed,
            };
            if field.name == "read-filter" && allowed.is_empty() {
                meta_text.push_str("Any value allowed");
            }
            if !allowed.is_empty() {
                meta_text.push_str(&format!("Possible values: {{{}}} ", allowed.join(", ")));
            }
            if !meta.mutex.is_empty() {
                meta_text.push_str(" Cannot be used in conjunction with argument(s)");
                for n in meta.mutex {
                    if let Some(Argument {
                        short,
                        cardinality: Cardinality::ReadFilter(other),
                        ..
                    }) = fields.iter().find(|f| f.name == *n)
                    {
                        meta_text.push(' ');
                        meta_text.push_str(other.member);
                        if !short.is_empty() {
                            meta_text.push_str(&format!(" ({short})"));
                        }
                    }
                }
            }
            &meta_text
        }
        Cardinality::SetRule => "Default value: UNION. Possible values: {UNION, INTERSECTION} ",
        Cardinality::MergeRule => "Default value: ALL. Possible values: {ALL, OVERLAPPING_ONLY} ",
        Cardinality::TenSeconds => "Default value: 10.0. ",
        Cardinality::Zero => "Default value: 0. ",
        Cardinality::Required => "Required. ",
        Cardinality::ManyRequired => "This argument must be specified at least once. Required. ",
        Cardinality::Optional => "Default value: null. ",
        Cardinality::ManyOptional => {
            "This argument may be specified 0 or more times. Default value: null. "
        }
        Cardinality::CramVersion => {
            meta_text = format!("Default value: {}. ", config.get("outputCramVersion"));
            &meta_text
        }
        Cardinality::Verbosity => "Default value: INFO. ",
        Cardinality::BoolTrue if field.name == "create-output-bam-index" => {
            meta_text = format!(
                "Default value: {}. Possible values: {{true, false}} ",
                config.get("createOutputBamIndex")
            );
            &meta_text
        }
        Cardinality::BoolTrue => "Default value: true. Possible values: {true, false} ",
        Cardinality::Bool => "Default value: false. Possible values: {true, false} ",
        Cardinality::Stringency => "Default value: SILENT. ",
    });
    if matches!(
        field.cardinality,
        Cardinality::Stringency | Cardinality::Verbosity
    ) {
        let stringency =
            env.find_class(if matches!(field.cardinality, Cardinality::Verbosity) {
                "htsjdk/samtools/util/Log$LogLevel"
            } else {
                "htsjdk/samtools/ValidationStringency"
            })?;
        let options = env
            .call_static_method(
                "org/broadinstitute/barclay/argparser/ArgumentDefinition",
                "getEnumOptions",
                "(Ljava/lang/Class;)Ljava/lang/String;",
                &[(&stringency).into()],
            )?
            .l()?;
        raw.push_str(&text(env, &options, "toString")?);
    }
    let raw = env.new_string(raw)?;
    let body = env
        .call_method(
            formatter,
            "getFormattedDescription",
            "(Ljava/lang/String;II)Ljava/lang/String;",
            &[(&raw).into(), 30.into(), 90.into()],
        )?
        .l()?;
    label.push_str(&text(env, &body, "toString")?);
    label.push('\n');
    Ok(label)
}

/// Barclay owns the standard options, column formatting and word wrapping; Rust supplies
/// the supported GATK argument declarations, since the GATK annotation classes are absent.
pub(crate) fn getUsage(
    env: &mut JNIEnv,
    tool: &str,
    summary: &str,
    config: &crate::gatk_config::GATKConfig,
    fields: &[Argument],
    enabled: Option<&[String]>,
) -> HtsResult<String> {
    getUsageWithReadFilter(env, tool, summary, "WellformedReadFilter", config, fields, enabled)
}

pub(crate) fn getUsageWithReadFilter(
    env: &mut JNIEnv,
    tool: &str,
    summary: &str,
    default_filter: &str,
    config: &crate::gatk_config::GATKConfig,
    fields: &[Argument],
    enabled: Option<&[String]>,
) -> HtsResult<String> {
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
    let definitions = env
        .call_method(
            &parser,
            "getNamedArgumentDefinitions",
            "()Ljava/util/List;",
            &[],
        )?
        .l()?;
    let size = env.call_method(&definitions, "size", "()I", &[])?.i()?;
    let empty_map = env
        .call_static_method(
            "java/util/Collections",
            "emptyMap",
            "()Ljava/util/Map;",
            &[],
        )?
        .l()?;
    let empty_plugins = env
        .call_static_method(
            "java/util/Collections",
            "emptyList",
            "()Ljava/util/List;",
            &[],
        )?
        .l()?;
    let mut optional = BTreeMap::new();
    let mut advanced = BTreeMap::new();
    let mut formatter = JObject::null();
    for idx in 0..size {
        let field = env
            .call_method(&definitions, "get", "(I)Ljava/lang/Object;", &[idx.into()])?
            .l()?;
        let name = text(env, &field, "getLongName")?;
        if matches!(
            name.as_str(),
            "help" | "version" | "arguments_file" | "showHidden"
        ) {
            let block = env
                .call_method(
                    &field,
                    "getArgumentUsage",
                    "(Ljava/util/Map;Ljava/util/Collection;II)Ljava/lang/String;",
                    &[
                        (&empty_map).into(),
                        (&empty_plugins).into(),
                        30.into(),
                        90.into(),
                    ],
                )?
                .l()?;
            let section = if name == "showHidden" {
                &mut advanced
            } else {
                &mut optional
            };
            section.insert(name.clone(), text(env, &block, "toString")?);
        }
        if name == "help" {
            formatter = field;
        }
    }
    if formatter.is_null() {
        return Err(Failure(3, "Barclay did not provide its help option".into()));
    }
    let mut conditional: BTreeMap<String, (String, BTreeMap<String, String>)> = BTreeMap::new();
    let mut required = BTreeMap::new();
    for field in fields {
        let txt = render(env, &formatter, default_filter, config, field, fields)?;
        if let Cardinality::ReadFilter(meta) = field.cardinality {
            if let Some(owner) = meta.owner {
                if enabled.is_none_or(|items| items.iter().any(|n| n == owner)) {
                    conditional
                        .entry(owner.to_ascii_lowercase())
                        .or_insert_with(|| (owner.to_owned(), BTreeMap::new()))
                        .1
                        .insert(field.name.to_ascii_lowercase(), txt);
                }
                continue;
            }
            if meta.advanced {
                advanced.insert(field.name.to_ascii_lowercase(), txt);
                continue;
            }
        }
        if matches!(
            field.cardinality,
            Cardinality::Required | Cardinality::ManyRequired
        ) {
            required.insert(field.name.to_owned(), txt);
        } else {
            optional.insert(field.name.to_ascii_lowercase(), txt);
        }
    }
    let summary = env.new_string(summary)?;
    let preamble = env
        .call_static_method(
            "org/broadinstitute/barclay/utils/Utils",
            "wrapParagraph",
            "(Ljava/lang/String;I)Ljava/lang/String;",
            &[(&summary).into(), JValue::Int(120)],
        )?
        .l()?;
    let mut output = format!(
        "USAGE: {tool} [arguments]\n\n{}\nVersion:{}\n",
        text(env, &preamble, "toString")?,
        crate::runtime_utils::getVersion(env)?
    );
    output.push_str("\n\nRequired Arguments:\n\n");
    for block in required.values() {
        output.push_str(block);
    }
    output.push_str("\nOptional Arguments:\n\n");
    for block in optional.values() {
        output.push_str(block);
    }
    output.push_str("\nAdvanced Arguments:\n\n");
    for block in advanced.values() {
        output.push_str(block);
    }
    if !conditional.is_empty() {
        output.push_str("Conditional Arguments for readFilter:\n\n");
        for (owner, fields) in conditional.values() {
            output.push_str(&format!("Valid only if \"{owner}\" is specified:\n"));
            for line in fields.values() {
                output.push_str(line);
            }
        }
    }
    Ok(output)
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
        // Barclay registered its own SpecialArgumentsCollection on this parser.
        if matches!(field.name, "help" | "version" | "showHidden" | "arguments_file") { continue; }
        env.with_local_frame(12, |env| -> HtsResult<()> {
            let aliases = env.new_object("java/util/ArrayList", "()V", &[])?;
            for name in [field.short, field.name]
                .into_iter()
                .filter(|s| !s.is_empty())
            {
                let j = env.new_string(name)?;
                env.call_method(&aliases, "add", "(Ljava/lang/Object;)Z", &[(&j).into()])?;
            }
            let doc = env.new_string(field.doc)?;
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

pub(crate) enum ParsedArguments<'arguments> {
    Help,
    Version,
    Values(Vec<(&'arguments Argument, Vec<String>)>, BTreeMap<&'static str,Vec<Option<String>>>),
}
pub(crate) fn strings(env: &mut JNIEnv, list: &JObject) -> HtsResult<Vec<String>> {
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
pub(crate) fn flag_set(env: &mut JNIEnv, parser: &JObject, options: &JObject, name: &str) -> HtsResult<bool> {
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
/// Barclay resolves tagged GATKPath arguments before a tool consumes the underlying path.
fn resolveTag(
    env: &mut JNIEnv,
    tags: &JObject,
    field: &Argument,
    value: &str,
    applied_tag: &mut Option<String>,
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
    if !matches!(field.kind,"GATKPath"|"FeatureInput") {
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
    *applied_tag = Some(text(env,&tag,"toString")?);
    let raw = env
        .call_method(&pair, "getRight", "()Ljava/lang/Object;", &[])?
        .l()?;
    text(env, &raw, "toString")
}

enum ParseStep<'a> {
    Ready(ParsedArguments<'a>),
    Expand(Vec<String>),
}

pub(crate) enum ArgumentExceptionSite {
    MutuallyExclusive,
    PluginDependency,
    InvertedDefault,
    UnknownReadFilter,
    Missing,
    MissingCollection,
    RequiredCollectionNull,
    InvalidCollectionNumber,
    Repeated,
    PrimitiveNull,
    Tagged(bool),
    InvalidEnum,
    InvalidNumber,
    OutOfRange,
    Positional,
}
impl ArgumentExceptionSite {
    pub(crate) fn error(self, failure: Failure) -> Failure {
        use crate::java_stack_trace::Site;
        const NAMED: &str = "org.broadinstitute.barclay.argparser.NamedArgumentDefinition";
        const PARSER: &str = "org.broadinstitute.barclay.argparser.CommandLineArgumentParser";
        const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
        const MAIN: &str = "org.broadinstitute.hellbender.Main";
        let exception = match self {
            Self::Missing | Self::MissingCollection => "org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument",
            Self::MutuallyExclusive | Self::PluginDependency | Self::InvertedDefault | Self::UnknownReadFilter | Self::RequiredCollectionNull | Self::Tagged(_) => "org.broadinstitute.barclay.argparser.CommandLineException",
            Self::OutOfRange => "org.broadinstitute.barclay.argparser.CommandLineException$OutOfRangeArgumentValue",
            _ => "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue",
        };
        let mut frames = Vec::new();
        let propagate = match self {
            Self::PluginDependency | Self::InvertedDefault | Self::UnknownReadFilter => {
                let line = if !matches!(self, Self::PluginDependency) {
                    const FILTER: &str = "org.broadinstitute.hellbender.cmdline.GATKPlugin.GATKReadFilterPluginDescriptor";
                    let descriptor_line = if matches!(self, Self::UnknownReadFilter) {
                        frames.extend([
                            Site::new(FILTER, "lambda$validateAndResolvePlugins$10", "GATKReadFilterPluginDescriptor.java", 374),
                            Site::new("java.base/java.util.ArrayList", "forEach", "ArrayList.java", 1511),
                        ]);
                        370
                    } else {
                        340
                    };
                    frames.extend([
                        Site::new(FILTER, "validateAndResolvePlugins", "GATKReadFilterPluginDescriptor.java", descriptor_line),
                        Site::new(PARSER, "lambda$validatePluginArgumentValues$16", "CommandLineArgumentParser.java", 622),
                        Site::new("java.base/java.util.HashMap$EntrySet", "forEach", "HashMap.java", 1126),
                    ]);
                    622
                } else {
                    606
                };
                frames.extend([
                    Site::new(PARSER, "validatePluginArgumentValues", "CommandLineArgumentParser.java", line),
                    Site::new(PARSER, "validateArgumentValues", "CommandLineArgumentParser.java", 577),
                ]);
                521
            }
            Self::Positional => 514,
            Self::RequiredCollectionNull => {
                frames.extend([Site::new(NAMED,"setCollectionValues","NamedArgumentDefinition.java",316),Site::new(NAMED,"setArgumentValues","NamedArgumentDefinition.java",282)]);497
            }
            Self::InvalidCollectionNumber => {
                frames.extend([Site::new("org.broadinstitute.barclay.argparser.ArgumentDefinition","constructFromString","ArgumentDefinition.java",281),Site::new(NAMED,"getValuePopulatedWithTags","NamedArgumentDefinition.java",527),Site::new(NAMED,"setCollectionValues","NamedArgumentDefinition.java",332),Site::new(NAMED,"setArgumentValues","NamedArgumentDefinition.java",282)]);497
            }
            Self::MutuallyExclusive | Self::Missing | Self::MissingCollection => {
                frames.extend([
                    Site::new(NAMED, "validateValues", "NamedArgumentDefinition.java", if matches!(self, Self::MutuallyExclusive) {401} else if matches!(self, Self::MissingCollection) {409} else {412}),
                    Site::new(
                        PARSER,
                        "validateArgumentValues",
                        "CommandLineArgumentParser.java",
                        579,
                    ),
                ]);
                521
            }
            Self::Tagged(multi) => {
                frames.push(Site::new(NAMED, "getValuePopulatedWithTags", "NamedArgumentDefinition.java", 539));
                let (method, line, caller) = if multi {
                    ("setCollectionValues", 332, 282)
                } else {
                    ("setScalarValue", 368, 284)
                };
                frames.push(Site::new(NAMED, method, "NamedArgumentDefinition.java", line));
                frames.push(Site::new(NAMED, "setArgumentValues", "NamedArgumentDefinition.java", caller));
                497
            }
            Self::PrimitiveNull | Self::Repeated | Self::InvalidEnum | Self::InvalidNumber | Self::OutOfRange => {
                let invalid = matches!(self, Self::InvalidEnum | Self::InvalidNumber);
                if matches!(self, Self::OutOfRange) {
                    frames.push(Site::new(NAMED, "checkArgumentRange", "NamedArgumentDefinition.java", 639));
                }
                if invalid {
                    frames.extend([
                        Site::new(
                            "org.broadinstitute.barclay.argparser.ArgumentDefinition",
                            "constructFromString",
                            "ArgumentDefinition.java",
                            if matches!(self, Self::InvalidNumber) { 281 } else { 256 },
                        ),
                        Site::new(
                            NAMED,
                            "getValuePopulatedWithTags",
                            "NamedArgumentDefinition.java",
                            527,
                        ),
                    ]);
                }
                frames.extend([
                    Site::new(
                        NAMED,
                        "setScalarValue",
                        "NamedArgumentDefinition.java",
                        match self {
                            Self::OutOfRange => 370,
                            Self::Repeated => 353,
                            Self::PrimitiveNull => 364,
                            _ => 368,
                        },
                    ),
                    Site::new(
                        NAMED,
                        "setArgumentValues",
                        "NamedArgumentDefinition.java",
                        284,
                    ),
                ]);
                497
            }
        };
        frames.extend([
            Site::new(
                PARSER,
                "propagateParsedValues",
                "CommandLineArgumentParser.java",
                propagate,
            ),
            Site::new(
                PARSER,
                "parseArguments",
                "CommandLineArgumentParser.java",
                170,
            ),
            Site::new(PROGRAM, "parseArgs", "CommandLineProgram.java", 244),
            Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 218),
            Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
            Site::new(MAIN, "mainEntry", "Main.java", 209),
            Site::new(MAIN, "main", "Main.java", 306),
        ]);
        failure.with_java_trace(exception, &frames)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ParseMode {
    Standard,
    Diagnostics,
    HaplotypeCaller,
}

impl ParseMode {
    fn expands_integer_list(self, name: &str) -> bool {
        self == Self::HaplotypeCaller && matches!(name, "gvcf-gq-bands" | "kmer-size")
    }
}

fn field_values(
    env: &mut JNIEnv,
    set: &JObject,
    tags: &JObject,
    field: &Argument,
    path_tags: &mut BTreeMap<&'static str,Vec<Option<String>>>,
    mode: ParseMode,
) -> HtsResult<Option<Vec<String>>> {
    let detailed = mode != ParseMode::Standard;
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
        Cardinality::ManyRequired
            | Cardinality::ManyOptional
            | Cardinality::ReadFilter(ReadFilterField {
                collection: true,
                ..
            })
    );
    if !multi && orig.len() > 1 {
        return Err(ArgumentExceptionSite::Repeated.error(Failure(
            1,
            format!(
                "Illegal argument value: Argument '{}' cannot be specified more than once.",
                alias(field)
            ),
        )));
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
            if matches!(
                field.cardinality,
                Cardinality::ManyRequired
                    | Cardinality::ReadFilter(ReadFilterField {
                        optional: false,
                        collection: true,
                        ..
                    })
            ) {
                return Err(ArgumentExceptionSite::RequiredCollectionNull.error(Failure(
                    1, format!("Non \"null\" value must be provided for '{}'",alias(field)))));
            }
            if match field.cardinality {
                Cardinality::ReadFilter(m) => m.primitive,
                // GenotypeCalculationArgumentCollection.snpHeterozygosity is boxed.
                _ if mode == ParseMode::HaplotypeCaller && field.name == "heterozygosity"
                    && field.kind == "Double" => false,
                _ => !multi && matches!(field.kind, "Boolean" | "Integer" | "Long" | "Double"),
            } {
                let failure = Failure(
                    1,
                    format!(
                        "Illegal argument value: Argument '{}' is not a nullable argument type.",
                        alias(field)
                    ),
                );
                return Err(if detailed {ArgumentExceptionSite::PrimitiveNull.error(failure)} else {failure});
            }
            applied.clear();
            path_tags.remove(field.name);
            continue;
        }
        let mut tag=None;
        let v = env.with_local_frame(12, |env| resolveTag(env, tags, field, value, &mut tag))
            .map_err(|e| if detailed && e.0 == 1 {ArgumentExceptionSite::Tagged(multi).error(e)} else {e})?;
        let expands = (multi && field.kind == "Integer" && mode.expands_integer_list(field.name))
            || (field.name == "variant" && multi && field.kind == "String")
            || matches!(field.name, "contamination-table" | "tumor-segmentation" | "orientation-bias-artifact-priors")
            || matches!(field.name, "normal-sample" | "founder-id" | "debug-read-name" | "flow-order-for-annotations" | "annotation" | "annotations-to-exclude" | "annotation-group" | "keep-specific-combined-raw-annotation" | "input" | "read-index" | "validation-type-to-exclude" | "resource" | "snp-tranche" | "indel-tranche")
            || matches!(
                field.cardinality,
                Cardinality::ReadFilter(ReadFilterField { expand: true, .. })
            );
        let before = applied.len();
        if expands && (v.ends_with(".args") || v.ends_with(".list")) {
            let file = env.new_string(v)?;
            let err = env
                .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
                .l()?;
            let list = env
                .call_static_method(
                    "org/broadinstitute/barclay/argparser/CommandLineArgumentParser",
                    "loadCollectionListFile",
                    "(Ljava/lang/String;Ljava/io/PrintStream;)Ljava/util/List;",
                    &[(&file).into(), (&err).into()],
                ).map_err(|error| collectionListException(env,error.into()))?
                .l()?;
            applied.extend(strings(env, &list)?);
        } else {
            applied.push(v);
        }
        if tag.is_some() {
            let tags=path_tags.entry(field.name).or_default();
            tags.resize(before,None);
            tags.resize(applied.len(),tag);
        }
    }
    Ok(Some(applied))
}

/// The running Barclay library constructs the original exception and its I/O cause.
fn collectionListException(env: &mut JNIEnv, error: Failure) -> Failure {
    use crate::java_stack_trace::{diagnostic, Site};
    const PARSER: &str = "org.broadinstitute.barclay.argparser.CommandLineArgumentParser";
    const NAMED: &str = "org.broadinstitute.barclay.argparser.NamedArgumentDefinition";
    const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    const MAIN: &str = "org.broadinstitute.hellbender.Main";
    let Ok(Some(thrown)) = crate::reference_types::exception_if(
        env, "org/broadinstitute/barclay/argparser/CommandLineException"
    ) else { return error; };
    let message = text(env,&thrown,"getMessage");
    if env.throw(jni::objects::JThrowable::from(thrown)).is_err() {return error;}
    let Ok(message) = message else {return error;};
    let rendered = diagnostic(env,error,&[
        Site::new(PARSER,"expandFromExpansionFile","CommandLineArgumentParser.java",649),
        Site::new(NAMED,"setCollectionValues","NamedArgumentDefinition.java",325),
        Site::new(NAMED,"setArgumentValues","NamedArgumentDefinition.java",282),
        Site::new(PARSER,"propagateParsedValues","CommandLineArgumentParser.java",497),
        Site::new(PARSER,"parseArguments","CommandLineArgumentParser.java",170),
        Site::new(PROGRAM,"parseArgs","CommandLineProgram.java",244),
        Site::new(PROGRAM,"instanceMain","CommandLineProgram.java",218),
        Site::new(MAIN,"runCommandLineProgram","Main.java",166),
        Site::new(MAIN,"mainEntry","Main.java",209),
        Site::new(MAIN,"main","Main.java",306),
    ]);
    crate::reference_types::DetailedFailure(1,message,Some(rendered.1))
}

type ArgumentBinder<'a> = dyn FnMut(&mut JNIEnv, &Argument, Vec<String>) -> HtsResult<()> + 'a;

enum ArgumentTarget<'a> {
    Values(Option<&'a mut ArgumentDisplay>, ParseMode, Option<&'a mut ToolUsage>),
    Bind(&'a mut ArgumentBinder<'a>),
}

// Barclay propagates each value before moving to the next OptionSpec. Use
// jopt-simple's own map order, including the handling of short aliases.
fn propagateParsedValues(
    env: &mut JNIEnv,
    fields: &[Argument],
    set: &JObject,
    tags: &JObject,
    bind: &mut ArgumentBinder,
) -> HtsResult<()> {
    let mut path_tags = BTreeMap::new();
    visitParsedOptions(env, set, |env, alias| {
        if let Some(field) = fields.iter().find(|f| f.name == alias || f.short == alias) {
            if let Some(values) = field_values(env, set, tags, field, &mut path_tags, ParseMode::Diagnostics)? {
                bind(env, field, values)?;
            }
        }
        Ok(())
    })
}

fn visitParsedOptions(
    env: &mut JNIEnv,
    set: &JObject,
    mut visit: impl FnMut(&mut JNIEnv, &str) -> HtsResult<()>,
) -> HtsResult<()> {
    let map = env.call_method(set, "asMap", "()Ljava/util/Map;", &[])?.l()?;
    let keys = env.call_method(map, "keySet", "()Ljava/util/Set;", &[])?.l()?;
    let iter = env.call_method(keys, "iterator", "()Ljava/util/Iterator;", &[])?.l()?;
    while env.call_method(&iter, "hasNext", "()Z", &[])?.z()? {
        env.with_local_frame(24, |env| -> HtsResult<()> {
            let spec = env.call_method(&iter, "next", "()Ljava/lang/Object;", &[])?.l()?;
            if !env.call_method(set, "has", "(Ljoptsimple/OptionSpec;)Z", &[(&spec).into()])?.z()? {
                return Ok(());
            }
            let names = env.call_method(spec, "options", "()Ljava/util/List;", &[])?.l()?;
            let first = env.call_method(names, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?;
            let alias = text(env, &first, "toString")?;
            visit(env, &alias)
        })?;
    }
    Ok(())
}

fn optionException(env: &mut JNIEnv, error: Failure) -> Failure {
    use crate::java_stack_trace::Site;
    let error = commandLineException(env, error);
    if error.0 != 1 {return error;}
    const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    let [_, run, entry, main] = commandLineCallerSites();
    error.with_java_trace("org.broadinstitute.barclay.argparser.CommandLineException", &[
        Site::new("org.broadinstitute.barclay.argparser.CommandLineArgumentParser", "parseArguments", "CommandLineArgumentParser.java", 149),
        Site::new(PROGRAM, "parseArgs", "CommandLineProgram.java", 244),
        Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 218),
        run, entry, main,
    ])
}

fn parse_once<'a>(
    env: &mut JNIEnv,
    parser: &JObject,
    options: &JObject,
    tags: &JObject,
    fields: &'a [Argument],
    raw: &[String],
    target: &mut ArgumentTarget,
) -> HtsResult<ParseStep<'a>> {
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
        ).map_err(|e| match target {
            ArgumentTarget::Bind(_) | ArgumentTarget::Values(_, ParseMode::Diagnostics | ParseMode::HaplotypeCaller, _) => optionException(env, e.into()),
            _ => e.into(),
        })?
        .l()?;
    if flag_set(env, parser, &set, "help")? {
        if let ArgumentTarget::Values(_, _, Some(usage)) = target {
            usage.hidden = flag_set(env, parser, &set, "showHidden")?;
        }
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
    let mut reference_tag = BTreeMap::new();
    match target {
        ArgumentTarget::Bind(bind) => propagateParsedValues(env, fields, &set, tags, *bind)?,
        ArgumentTarget::Values(display, mode, usage) => {
            if let Some(display) = display {display.capture(env,fields,&set,tags,*mode)?;}
            if let Some(usage) = usage {
                // Explicit help reads the flag directly. For an argument error,
                // SHOW_HIDDEN only takes effect once Barclay propagates it.
                if flag_set(env, parser, &set, "showHidden")? {
                    visitParsedOptions(env, &set, |_, alias| {
                        if alias == "showHidden" {
                            usage.hidden = true;
                        } else if !usage.hidden {
                            if let Some(field) = fields.iter().find(|f| f.name == alias || f.short == alias) {
                                usage.before_hidden.push(field.name);
                            }
                        }
                        Ok(())
                    })?;
                }
            }
            for field in fields {
                if let Some(applied) = env.with_local_frame(16, |env| {
                    field_values(env, &set, tags, field, &mut reference_tag, *mode)
                }).inspect_err(|_| {
                    if let Some(usage) = usage { usage.validating = Some(field.name); }
                })? {
                    values.push((field, applied));
                }
            }
        }
    }
    let extra = env
        .call_method(&set, "nonOptionArguments", "()Ljava/util/List;", &[])?
        .l()?;
    let positional = strings(env, &extra)?;
    if !positional.is_empty() {
        return Err(ArgumentExceptionSite::Positional.error(Failure(1,format!("Illegal argument value: Positional arguments were provided ',{}}}' but no positional argument is defined for this tool.",positional.join("{")))));
    }
    Ok(ParseStep::Ready(ParsedArguments::Values(values, reference_tag)))
}

pub(crate) fn platformArguments(
    env: &mut JNIEnv,
    args: &[impl AsRef<std::ffi::OsStr>],
) -> HtsResult<Vec<String>> {
    // The Unix Java launcher decodes each argv byte string using its platform charset.
    #[cfg(unix)]
    let raw: Vec<String> = args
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
    let raw: Vec<String> = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or_else(|| Failure(1, "Invalid command-line argument encoding".into()))
        })
        .collect::<HtsResult<_>>()?;
    Ok(raw)
}
pub(crate) fn parseArgs<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    args: &[impl AsRef<std::ffi::OsStr>],
) -> HtsResult<ParsedArguments<'a>> {
    let raw = platformArguments(env, args)?;
    parseDecodedArgs(env, fields, raw)
}
pub(crate) fn parseDecodedArgs<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    raw: Vec<String>,
) -> HtsResult<ParsedArguments<'a>> {
    parseWithDisplay(env, fields, raw, None)
}
pub(crate) fn parseWithDisplay<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    raw: Vec<String>,
    display: Option<&mut ArgumentDisplay>,
) -> HtsResult<ParsedArguments<'a>> {
    parseTarget(env, fields, raw, ArgumentTarget::Values(display, ParseMode::Standard, None))
}
pub(crate) fn parseWithDisplayAndDiagnostics<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    raw: Vec<String>,
    display: &mut ArgumentDisplay,
) -> HtsResult<ParsedArguments<'a>> {
    parseTarget(env, fields, raw, ArgumentTarget::Values(Some(display), ParseMode::Diagnostics, None))
}
pub(crate) fn parseHaplotypeCallerWithDisplayAndDiagnostics<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    raw: Vec<String>,
    display: &mut ArgumentDisplay,
) -> HtsResult<ParsedArguments<'a>> {
    parseTarget(env, fields, raw, ArgumentTarget::Values(Some(display), ParseMode::HaplotypeCaller, None))
}
pub(crate) fn parseWithDiagnostics<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    raw: Vec<String>,
) -> HtsResult<ParsedArguments<'a>> {
    parseTarget(env, fields, raw, ArgumentTarget::Values(None, ParseMode::Diagnostics, None))
}

/// Tools with both ordinary and hidden help in their release resources.
#[derive(Default)]
pub(crate) struct ToolUsage {
    #[cfg(feature = "jdk-math")]
    pub(crate) enabled: Option<Vec<String>>,
    #[cfg(feature = "jdk-math")]
    read_filter_config: Option<crate::gatk_config::GATKConfig>,
    pub(crate) validating: Option<&'static str>,
    hidden: bool,
    before_hidden: Vec<&'static str>,
}

#[cfg(feature = "jdk-math")]
impl ToolUsage {
    pub(crate) fn parse<'a>(
        &mut self,
        env: &mut JNIEnv,
        fields: &'a [Argument],
        raw: Vec<String>,
        display: Option<&mut ArgumentDisplay>,
    ) -> HtsResult<ParsedArguments<'a>> {
        parseTarget(env, fields, raw, ArgumentTarget::Values(display, ParseMode::Diagnostics, Some(self)))
    }

    pub(crate) fn configureReadFilters(&mut self, config: &crate::gatk_config::GATKConfig, discovered: &[&str]) {
        self.read_filter_config = (discovered != crate::read_walker::filter_options::header::NAMES)
            .then(|| config.clone());
    }

    pub(crate) fn print_help(&self, env: &mut JNIEnv, tool: &str) -> HtsResult<()> {
        let kind = if self.hidden { "hidden" } else { "help" };
        if let Some(config) = &self.read_filter_config {
            return print_configured_read_filter_usage(env, tool, kind, config, None);
        }
        print_usage(env, tool, kind)
    }

    pub(crate) fn report(&self, env: &mut JNIEnv, tool: &str, failure: Failure) -> std::process::ExitCode {
        report_with_usage(env, failure, |env| {
            let early = self.validating.is_some_and(|name| self.before_hidden.contains(&name));
            let kind = if self.hidden && !early { "hidden" } else { "help" };
            if let Some(config) = &self.read_filter_config {
                print_configured_read_filter_usage(env, tool, kind, config, self.enabled.as_deref())?;
                eprintln!();
                Ok(())
            } else if let Some(names) = &self.enabled {
                print_plugin_usage(env, tool, names, kind)
            } else {
                print_usage(env, tool, kind)?;
                eprintln!();
                Ok(())
            }
        })
    }
}

fn parseTarget<'a>(
    env: &mut JNIEnv,
    fields: &'a [Argument],
    mut raw: Vec<String>,
    mut target: ArgumentTarget,
) -> HtsResult<ParsedArguments<'a>> {
    let (parser, options, tags) = getCommandLineParser(env, fields)?;
    loop {
        let next = env.with_local_frame(64, |env| {
            parse_once(
                env,
                &parser,
                &options,
                &tags,
                fields,
                &raw,
                &mut target,
            )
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

/// CommandLineProgram's POSIX temporary-file probe. No contents are executed.
fn tryToWriteAnExecutableFileAndWarnOnFailure(
    env: &mut JNIEnv,
    owner: &str,
    path: &JObject,
) -> HtsResult<()> {
    let mut temp = JObject::null();
    let attempt = (|| -> HtsResult<()> {
        let fs = env
            .call_method(path, "getFileSystem", "()Ljava/nio/file/FileSystem;", &[])?
            .l()?;
        let views = env
            .call_method(fs, "supportedFileAttributeViews", "()Ljava/util/Set;", &[])?
            .l()?;
        let posix = env.new_string("posix")?;
        if !env
            .call_method(
                views,
                "contains",
                "(Ljava/lang/Object;)Z",
                &[(&posix).into()],
            )?
            .z()?
        {
            return Ok(());
        }
        let prefix = env.new_string("gatk_exec_test")?;
        let none = JObject::null();
        let attrs =
            env.new_object_array(0, "java/nio/file/attribute/FileAttribute", JObject::null())?;
        temp=env.call_static_method("java/nio/file/Files","createTempFile","(Ljava/nio/file/Path;Ljava/lang/String;Ljava/lang/String;[Ljava/nio/file/attribute/FileAttribute;)Ljava/nio/file/Path;",&[path.into(),(&prefix).into(),(&none).into(),(&attrs).into()])?.l()?;
        let opts = env.new_object_array(0, "java/nio/file/LinkOption", JObject::null())?;
        let perms = env
            .call_static_method(
                "java/nio/file/Files",
                "getPosixFilePermissions",
                "(Ljava/nio/file/Path;[Ljava/nio/file/LinkOption;)Ljava/util/Set;",
                &[(&temp).into(), (&opts).into()],
            )?
            .l()?;
        for n in ["OWNER_EXECUTE", "GROUP_EXECUTE", "OTHERS_EXECUTE"] {
            let permission = env
                .get_static_field(
                    "java/nio/file/attribute/PosixFilePermission",
                    n,
                    "Ljava/nio/file/attribute/PosixFilePermission;",
                )?
                .l()?;
            env.call_method(
                &perms,
                "add",
                "(Ljava/lang/Object;)Z",
                &[(&permission).into()],
            )?;
        }
        env.call_static_method(
            "java/nio/file/Files",
            "setPosixFilePermissions",
            "(Ljava/nio/file/Path;Ljava/util/Set;)Ljava/nio/file/Path;",
            &[(&temp).into(), (&perms).into()],
        )?;
        if !env
            .call_static_method(
                "java/nio/file/Files",
                "isExecutable",
                "(Ljava/nio/file/Path;)Z",
                &[(&temp).into()],
            )?
            .z()?
        {
            crate::logging_utils::log(env, owner, "warn", "User has permissions to create executable files within the configured temporary directory, but cannot execute those files. It is possible the directory has been mounted using the 'noexec' flag. This can cause issues for some GATK tools. You can specify a different directory using --tmp-dir")?;
        }
        Ok(())
    })();
    if let Err(e) = attempt {
        let Some(thrown) = crate::reference_types::exception_if(env, "java/lang/Exception")? else {
            return Err(e);
        };
        crate::logging_utils::log(env, owner, "warn", "Cannot create executable files within the configured temporary directory. It is possible this user does not have the proper permissions to execute files within this directory. This can cause issues for some GATK tools. You can specify a different directory using --tmp-dir")?;
        let logger = crate::logging_utils::getLogger(env, owner)?;
        env.call_method(
            logger,
            "debug",
            "(Ljava/lang/Object;)V",
            &[(&thrown).into()],
        )?;
    }
    if let Err(e) = env.call_static_method(
        "java/nio/file/Files",
        "deleteIfExists",
        "(Ljava/nio/file/Path;)Z",
        &[(&temp).into()],
    ) {
        let Some(thrown) = crate::reference_types::exception_if(env, "java/lang/Exception")? else {
            return Err(e.into());
        };
        let logger = crate::logging_utils::getLogger(env, owner)?;
        let message = env.new_string("Failed to delete temp file for testing temp dir")?;
        env.call_method(
            logger,
            "warn",
            "(Ljava/lang/String;Ljava/lang/Throwable;)V",
            &[(&message).into(), (&thrown).into()],
        )?;
    }
    Ok(())
}

fn initializeTmpDir(env: &mut JNIEnv, owner: &str, value: Option<&str>) -> HtsResult<()> {
    let prop = env.new_string("java.io.tmpdir")?;
    let name = if let Some(s) = value {
        s.to_owned()
    } else {
        let v = env
            .call_static_method(
                "java/lang/System",
                "getProperty",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&prop).into()],
            )?
            .l()?;
        text(env, &v, "toString")?
    };
    let spec = crate::reference_types::hts_path(env, &name)?;
    let path = crate::reference_types::nio(env, &spec)?;
    let fs = env
        .call_method(&path, "getFileSystem", "()Ljava/nio/file/FileSystem;", &[])?
        .l()?;
    let provider = env
        .call_method(
            fs,
            "provider",
            "()Ljava/nio/file/spi/FileSystemProvider;",
            &[],
        )?
        .l()?;
    let access = env.new_object_array(2, "java/nio/file/AccessMode", JObject::null())?;
    for (i, n) in ["READ", "WRITE"].iter().enumerate() {
        let val = env
            .get_static_field("java/nio/file/AccessMode", *n, "Ljava/nio/file/AccessMode;")?
            .l()?;
        env.set_object_array_element(&access, i as i32, &val)?;
    }
    if let Err(err) = env.call_method(
        provider,
        "checkAccess",
        "(Ljava/nio/file/Path;[Ljava/nio/file/AccessMode;)V",
        &[(&path).into(), (&access).into()],
    ) {
        let cause = match crate::reference_types::exception_if(env, "java/io/IOException")? {
            Some(cause) => cause,
            None => return Err(err.into()),
        };
        let denied_or_missing = env.is_instance_of(&cause, "java/nio/file/AccessDeniedException")?
            || env.is_instance_of(&cause, "java/nio/file/NoSuchFileException")?;
        let reason = if denied_or_missing {
            env.new_string("should exist and have read/write access")?.into()
        } else {
            env.call_method(&cause, "getMessage", "()Ljava/lang/String;", &[])?.l()?
        };
        let class = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
        let site = |line| crate::java_stack_trace::Site::new(
            class, "instanceMainPostParseArgs", "CommandLineProgram.java", line,
        );
        return Err(crate::user_exception::BadTempDir::new_path(
            env, &path, &reason, &cause, site(170), site(if denied_or_missing { 180 } else { 183 }),
        )?);
    }
    tryToWriteAnExecutableFileAndWarnOnFailure(env, owner, &path)?;
    let absolute = crate::io_utils::getAbsolutePathWithoutFileProtocol(env, &path)?;
    env.call_static_method(
        "java/lang/System",
        "setProperty",
        "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
        &[(&prop).into(), (&absolute).into()],
    )?;
    Ok(())
}

#[allow(non_upper_case_globals)]
pub(crate) const tmpDir: Argument = Argument {
    name: arg::TMP_DIR_NAME,
    short: "",
    kind: "GATKPath",
    cardinality: Cardinality::Optional,
    doc: "Temp directory to use.",
};

/// Main.printDecoratedExceptionMessage and handleUserException write this diagnostic.
pub(crate) fn printDecoratedUserException(message: &str) -> String {
    let stars = "***********************************************************************";
    format!("{stars}\n\nA USER ERROR has occurred: {message}\n\n{stars}\nSet the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.")
}

#[allow(non_upper_case_globals)]
pub(crate) const QUIET: Argument = Argument {
    name: arg::QUIET_NAME,
    short: "",
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "Whether to suppress job-summary info on System.err.",
};

fn system_property(env: &mut JNIEnv, name: &str) -> HtsResult<String> {
    let key = env.new_string(name)?;
    let s = env
        .call_static_method(
            "java/lang/System",
            "getProperty",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?;
    text(env, &s, "toString")
}
pub(crate) fn now<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/time/ZonedDateTime",
            "now",
            "()Ljava/time/ZonedDateTime;",
            &[],
        )?
        .l()?)
}
use crate::utils::getDateTimeForDisplay;
pub(crate) fn toolInfo(env: &mut JNIEnv, owner: &str, s: &str) -> HtsResult<()> {
    crate::logging_utils::log(env, owner, "info", s)
}
fn printLibraryVersions(env: &mut JNIEnv, owner: &str, attrs: &JObject) -> HtsResult<()> {
    for (label, key) in [
        ("HTSJDK Version", "htsjdk-Version"),
        ("Picard Version", "Picard-Version"),
        ("Built for Spark Version", "Spark-Version"),
    ] {
        let v = crate::runtime_utils::attribute(env, attrs, key)?;
        toolInfo(env, owner, &format!("{label}: {v}"))?;
    }
    Ok(())
}
fn printSettings(
    env: &mut JNIEnv,
    owner: &str,
    retries: i32,
    payer: Option<&str>,
    verbosity: &str,
    config: &crate::gatk_config::GATKConfig,
) -> HtsResult<()> {
    if verbosity == "DEBUG" {
        let map = env
            .call_static_method(
                "htsjdk/samtools/Defaults",
                "allDefaults",
                "()Ljava/util/SortedMap;",
                &[],
            )?
            .l()?;
        let entries = env
            .call_method(map, "entrySet", "()Ljava/util/Set;", &[])?
            .l()?;
        let it = env
            .call_method(entries, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
            env.with_local_frame(10, |env| -> HtsResult<()> {
                let entry = env
                    .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                    .l()?;
                let key = env
                    .call_method(&entry, "getKey", "()Ljava/lang/Object;", &[])?
                    .l()?;
                let value = env
                    .call_method(entry, "getValue", "()Ljava/lang/Object;", &[])?
                    .l()?;
                let key = text(env, &key, "toString")?;
                let value = if value.is_null() {
                    "null".to_owned()
                } else {
                    text(env, &value, "toString")?
                };
                toolInfo(env, owner, &format!("HTSJDK Defaults.{key} : {value}"))
            })?;
        }
        crate::config_factory::logConfigFields(env, config)?;
    } else {
        let level = env
            .get_static_field("htsjdk/samtools/Defaults", "COMPRESSION_LEVEL", "I")?
            .i()?;
        toolInfo(
            env,
            owner,
            &format!("HTSJDK Defaults.COMPRESSION_LEVEL : {level}"),
        )?;
        for n in [
            "USE_ASYNC_IO_READ_FOR_SAMTOOLS",
            "USE_ASYNC_IO_WRITE_FOR_SAMTOOLS",
            "USE_ASYNC_IO_WRITE_FOR_TRIBBLE",
        ] {
            let v = env
                .get_static_field("htsjdk/samtools/Defaults", n, "Z")?
                .z()?;
            toolInfo(env, owner, &format!("HTSJDK Defaults.{n} : {v}"))?;
        }
    }
    for (factory, factory_class, name) in [
        (
            "Deflater",
            "htsjdk/samtools/util/BlockCompressedOutputStream",
            "Deflater",
        ),
        (
            "Inflater",
            "htsjdk/samtools/util/BlockGunzipper",
            "Inflater",
        ),
    ] {
        let v = env
            .call_static_method(
                factory_class,
                format!("getDefault{factory}Factory"),
                format!("()Lhtsjdk/samtools/util/zip/{factory}Factory;"),
                &[],
            )?
            .l()?;
        let intel = format!("com/intel/gkl/compression/Intel{name}Factory");
        let using = env.is_instance_of(&v, &*intel)?
            && env
                .call_method(v, format!("usingIntel{name}"), "()Z", &[])?
                .z()?;
        toolInfo(
            env,
            owner,
            &format!("{factory}: {}{name}", if using { "Intel" } else { "Jdk" }),
        )?;
    }
    let config = crate::bucket_utils::getCloudStorageConfiguration(env, retries, None)?;
    let actual = env
        .call_method(config, "maxChannelReopens", "()I", &[])?
        .i()?;
    toolInfo(env, owner, &format!("GCS max retries/reopens: {actual}"))?;
    match payer.filter(|s| !s.is_empty()) {
        Some(project) => toolInfo(
            env,
            owner,
            &format!("Requester pays: enabled. Billed to: {project}"),
        ),
        None => toolInfo(env, owner, "Requester pays: disabled"),
    }
}
pub(crate) fn printStartupMessage(
    env: &mut JNIEnv,
    owner: &str,
    start: &JObject,
    retries: i32,
    payer: Option<&str>,
    verbosity: &str,
    config: &crate::gatk_config::GATKConfig,
) -> HtsResult<()> {
    let title = crate::runtime_utils::getToolkitName(env)?;
    let version = crate::runtime_utils::getVersion(env)?;
    toolInfo(env, owner, &"-".repeat(60))?;
    toolInfo(env, owner, &format!("{title} v{version}"))?;
    toolInfo(
        env,
        owner,
        &format!("For support and documentation go to {}", crate::help_constants::GATK_MAIN_SITE),
    )?;
    let user = system_property(env, "user.name")?;
    let addr = env
        .call_static_method(
            "java/net/InetAddress",
            "getLocalHost",
            "()Ljava/net/InetAddress;",
            &[],
        )?
        .l()?;
    let host = text(env, &addr, "getHostName")?;
    let os = system_property(env, "os.name")?;
    let ver = system_property(env, "os.version")?;
    let arch = system_property(env, "os.arch")?;
    toolInfo(
        env,
        owner,
        &format!("Executing as {user}@{host} on {os} v{ver} {arch}"),
    )?;
    let jvm = system_property(env, "java.vm.name")?;
    let runtime = system_property(env, "java.runtime.version")?;
    toolInfo(env, owner, &format!("Java runtime: {jvm} v{runtime}"))?;
    let date = getDateTimeForDisplay(env, start)?;
    toolInfo(env, owner, &format!("Start Date/Time: {date}"))?;
    toolInfo(env, owner, &"-".repeat(60))?;
    toolInfo(env, owner, &"-".repeat(60))?;
    if let Some(attrs) = crate::runtime_utils::getManifest(env)? {
        printLibraryVersions(env, owner, &attrs)?;
    }
    printSettings(env, owner, retries, payer, verbosity, config)
}
pub(crate) fn printCompletion(env: &mut JNIEnv, owner: &str, start: &JObject) -> HtsResult<()> {
    let end = now(env)?;
    let date = getDateTimeForDisplay(env, &end)?;
    let elapsed = env
        .call_static_method(
            "java/time/Duration",
            "between",
            "(Ljava/time/temporal/Temporal;Ljava/time/temporal/Temporal;)Ljava/time/Duration;",
            &[start.into(), (&end).into()],
        )?
        .l()?;
    let ms = env.call_method(elapsed, "toMillis", "()J", &[])?.j()?;
    let fmt = env.new_string("#,##0.00")?;
    let decimal = env.new_object(
        "java/text/DecimalFormat",
        "(Ljava/lang/String;)V",
        &[(&fmt).into()],
    )?;
    let value = env
        .call_method(
            decimal,
            "format",
            "(D)Ljava/lang/String;",
            &[(ms as f64 / 60000.0).into()],
        )?
        .l()?;
    let value = text(env, &value, "toString")?;
    eprintln!("[{date}] {owner} done. Elapsed time: {value} minutes.");
    let runtime = env
        .call_static_method(
            "java/lang/Runtime",
            "getRuntime",
            "()Ljava/lang/Runtime;",
            &[],
        )?
        .l()?;
    let mem = env.call_method(runtime, "totalMemory", "()J", &[])?.j()?;
    eprintln!("Runtime.totalMemory()={mem}");
    Ok(())
}

#[allow(non_upper_case_globals)]
pub(crate) const NIO_MAX_REOPENS: Argument = Argument {
    name: arg::NIO_MAX_REOPENS_LONG_NAME,
    short: arg::NIO_MAX_REOPENS_SHORT_NAME,
    kind: "Integer",
    doc: "If the GCS bucket channel errors out, how many times it will attempt to re-initiate the connection",
    cardinality: Cardinality::ReleaseDefault("20"),
};

#[allow(non_upper_case_globals)]
pub(crate) const NIO_PROJECT_FOR_REQUESTER_PAYS: Argument = Argument {
    name: arg::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME,
    short: "",
    kind: "String",
    doc: "Project to bill when accessing \"requester pays\" buckets. If unset, these buckets cannot be accessed.  User must have storage.buckets.get permission on the bucket being accessed.",
    cardinality: Cardinality::ReleaseDefault(""),
};

#[allow(non_upper_case_globals)]
pub(crate) const VERBOSITY: Argument = Argument {
    name: arg::VERBOSITY_NAME,
    short: arg::VERBOSITY_NAME,
    kind: "LogLevel",
    doc: "Control verbosity of logging.",
    cardinality: Cardinality::Verbosity,
};

#[allow(non_upper_case_globals)]
pub(crate) const GATK_CONFIG_FILE: Argument = Argument {
    name: arg::GATK_CONFIG_FILE_OPTION,
    short: "",
    kind: "String",
    doc: "A configuration file to use with the GATK.",
    cardinality: Cardinality::Optional,
};

pub(crate) fn usage_bytes(env: &mut JNIEnv, tool: &str, kind: &str) -> HtsResult<Vec<u8>> {
    use jni::objects::JByteArray;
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
    Ok(env.convert_byte_array(JByteArray::from(bytes))?)
}

pub(crate) fn print_usage(env: &mut JNIEnv, tool: &str, kind: &str) -> HtsResult<()> {
    use std::io::Write;
    let data = usage_bytes(env, tool, kind)?;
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
    report_with_usage(env, failure, |env| {
        let usage = if include_conditional { "help" } else { "usage" };
        if let Err(crate::reference_types::DetailedFailure(_, err, _)) = print_usage(env, tool, usage) {
            eprintln!("{err}");
        }
        if include_conditional {
            eprintln!();
        }
        Ok(())
    })
}

pub(crate) fn report_with_usage(
    env: &mut JNIEnv,
    failure: Failure,
    usage: impl FnOnce(&mut JNIEnv) -> HtsResult<()>,
) -> std::process::ExitCode {
    let crate::reference_types::DetailedFailure(code, message, trace) = crate::reference_types::pending(env, failure);
    if code == 1 {
        if let Err(crate::reference_types::DetailedFailure(_, err, _)) = usage(env) {
            eprintln!("{err}");
        }
    }
    let message = diagnosticMessage(env,code,message,trace);
    // Use the same PrintStream encoding as the original launcher.
    if printErrorLine(env, &message).is_err() {
        eprintln!("{message}");
    }
    std::process::ExitCode::from(code)
}

pub(crate) fn diagnosticMessage(env: &mut JNIEnv, code: u8, message: String, trace: Option<String>) -> String {
    if matches!(code, 1 | 2) {
        if let Some(trace)=trace.filter(|_|crate::main_program::printStackTraceOnUserExceptions(env).unwrap_or(false)) {
            let stars="***********************************************************************";
            format!("{stars}\n\nA USER ERROR has occurred: {message}\n\n{stars}\n{trace}")
        } else {printDecoratedUserException(&message)}
    } else {
        message
    }
}

pub(crate) fn printErrorLine(env: &mut JNIEnv, message: &str) -> HtsResult<()> {
    let err = env
        .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
        .l()?;
    let line = env.new_string(message)?;
    env.call_method(err, "println", "(Ljava/lang/String;)V", &[(&line).into()])?;
    Ok(())
}

/// GATKPath(String) delegates to the release HTSJDK constructor when Barclay assigns each value.
pub(crate) fn validateGATKPaths(
    env: &mut JNIEnv,
    field: &Argument,
    values: &[String],
) -> HtsResult<()> {
    if !matches!(field.kind, "GATKPath" | "FeatureInput") {
        return Ok(());
    }
    for value in values {
        env.with_local_frame(4, |env| parseGATKPath(env, field, value).map(|_| ()))?;
    }
    Ok(())
}

#[allow(non_snake_case)]
pub(crate) fn parseGATKPath<'j>(
    env: &mut JNIEnv<'j>,
    field: &Argument,
    value: &str,
) -> HtsResult<JObject<'j>> {
    let raw = env.new_string(value)?;
    match env.new_object(
        "htsjdk/io/HtsPath",
        "(Ljava/lang/String;)V",
        &[(&raw).into()],
    ) {
        Ok(path) => Ok(path),
        Err(error) => {
            if !env.exception_check()? {
                return Err(error.into());
            }
            env.exception_clear()?;
            Err(Failure(1,format!("Argument {} has a bad value: {value}. Failure constructing '{}' from the string '{value}'.",field.name,field.kind)))
        }
    }
}

#[allow(non_upper_case_globals)]
pub(crate) const useJdkDeflater: Argument = Argument {
    name: arg::USE_JDK_DEFLATER_LONG_NAME,
    short: arg::USE_JDK_DEFLATER_SHORT_NAME,
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "Whether to use the JdkDeflater (as opposed to IntelDeflater)",
};

#[allow(non_upper_case_globals)]
pub(crate) const useJdkInflater: Argument = Argument {
    name: arg::USE_JDK_INFLATER_LONG_NAME,
    short: arg::USE_JDK_INFLATER_SHORT_NAME,
    kind: "Boolean",
    cardinality: Cardinality::Bool,
    doc: "Whether to use the JdkInflater (as opposed to IntelInflater)",
};

pub(crate) fn integerValue(
    env: &mut JNIEnv,
    field: &Argument,
    val: Option<&str>,
) -> HtsResult<i32> {
    let raw = val.unwrap_or("null");
    let string = env.new_string(raw)?;
    match env.call_static_method(
        "java/lang/Integer",
        "parseInt",
        "(Ljava/lang/String;)I",
        &[(&string).into()],
    ) {
        Ok(value) => Ok(value.i()?),
        Err(e) => {
            if env.exception_check()? {
                let exception = env.exception_occurred()?;
                env.exception_clear()?;
                if env.is_instance_of(&exception, "java/lang/NumberFormatException")? {
                    return Err(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.",field.name)));
                }
                env.throw(exception)?;
            }
            Err(e.into())
        }
    }
}
pub(crate) fn verbosityValue(
    env: &mut JNIEnv,
    field: &Argument,
    val: Option<&str>,
) -> HtsResult<Option<String>> {
    if val.is_some_and(|v| !matches!(v, "ERROR" | "WARNING" | "INFO" | "DEBUG")) {
        let v = val.unwrap();
        let cls = env.find_class("htsjdk/samtools/util/Log$LogLevel")?;
        let opts = env
            .call_static_method(
                "org/broadinstitute/barclay/argparser/ArgumentDefinition",
                "getEnumOptions",
                "(Ljava/lang/Class;)Ljava/lang/String;",
                &[(&cls).into()],
            )?
            .l()?;
        return Err(ArgumentExceptionSite::InvalidEnum.error(Failure(1,format!("Argument {} has a bad value: {v}. '{v}' is not a valid value for {}. Allowed values are {}",field.name,field.kind,text(env,&opts,"toString")?))));
    }
    Ok(val.map(str::to_owned))
}

pub(crate) fn run_native_command(
    args: &[std::ffi::OsString],
    instance_main: impl FnOnce(&mut JNIEnv, Vec<String>, bool) -> HtsResult<()>,
) -> std::process::ExitCode {
    use std::process::ExitCode;
    let run = crate::read_runtime::with_command_jvm(|env, already_attached| {
        run_command_in_jvm(env, args, already_attached, instance_main)
    });
    match run {
        Ok(code) => code,
        Err(crate::reference_types::DetailedFailure(code, msg, _)) => {
            eprintln!("{msg}");
            ExitCode::from(code)
        }
    }
}

pub(crate) fn run_command_in_jvm(
    env: &mut JNIEnv,
    args: &[std::ffi::OsString],
    already_attached: bool,
    instance_main: impl FnOnce(&mut JNIEnv, Vec<String>, bool) -> HtsResult<()>,
) -> HtsResult<std::process::ExitCode> {
    use std::process::ExitCode;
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
    if previous.is_null() && !already_attached {
        // JNI-attached native threads initially lack the application class loader installed by java.main.
        let loader = env
            .call_static_method(
                "java/lang/ClassLoader",
                "getSystemClassLoader",
                "()Ljava/lang/ClassLoader;",
                &[],
            )?
            .l()?;
        env.call_method(
            &thread,
            "setContextClassLoader",
            "(Ljava/lang/ClassLoader;)V",
            &[(&loader).into()],
        )?;
    }
    let result = platformArguments(env, args)
        .and_then(|raw| instance_main(env, raw, already_attached))
        .map_err(|error| commandLineException(env, error));
    env.call_method(
        &thread,
        "setContextClassLoader",
        "(Ljava/lang/ClassLoader;)V",
        &[(&previous).into()],
    )?;
    match result {
        Ok(()) => Ok(ExitCode::SUCCESS),
        Err(crate::reference_types::DetailedFailure(code, message, trace)) => {
            let msg = diagnosticMessage(env,code,message,trace);
            printErrorLine(env, &msg)?;
            Ok(ExitCode::from(code))
        }
    }
}

/// Set backend and logging options once, around the tool's engine lifecycle.
pub(crate) fn runConfiguredTool(
    env: &mut JNIEnv,
    owner: &str,
    config: &crate::gatk_config::GATKConfig,
    options: &crate::gatk_tool::cli::Options,
    run: impl FnOnce(&mut JNIEnv) -> HtsResult<()>,
) -> HtsResult<()> {
    let level = options.verbosity.as_deref().unwrap_or("");
    let retries = options.retries.unwrap_or(config.gcsMaxRetries());
    let start = now(env)?;
    crate::logging_utils::setLoggingLevel(env, level)?;
    instanceMainPostParseArgs(
        env,
        owner,
        options.tmp_dir.as_deref(),
        options.use_jdk_deflater.unwrap_or(false),
        options.use_jdk_inflater.unwrap_or(false),
    )?;
    crate::bucket_utils::setGlobalNIODefaultOptions(env, retries, options.payer.as_deref())?;
    if !options.quiet {
        if let Err(e) = printStartupMessage(
            env,
            owner,
            &start,
            retries,
            options.payer.as_deref(),
            level,
            config,
        ) {
            if crate::reference_types::exception_if(env, "java/lang/Exception")?.is_none() {
                return Err(e);
            }
        }
    }
    let result = run(env).map_err(|e| commandLineException(env, e));
    let done = if options.quiet {
        Ok(())
    } else {
        printCompletion(env, owner, &start)
    };
    result.and(done)
}

#[derive(Default)]
pub(crate) struct ArgumentDisplay(pub std::collections::BTreeMap<&'static str, Vec<String>>);
impl ArgumentDisplay {
    fn capture(
        &mut self,
        env: &mut JNIEnv,
        fields: &[Argument],
        set: &JObject,
        tags: &JObject,
        mode: ParseMode,
    ) -> HtsResult<()> {
        let names = fields.iter().map(|f| f.name).chain([
            "help",
            "version",
            "showHidden",
            "arguments_file",
        ]);
        for name in names {
            env.with_local_frame(16,|env|->HtsResult<()> {
                let key=env.new_string(name)?;
                if !env.call_method(set,"has","(Ljava/lang/String;)Z",&[(&key).into()])?.z()? {return Ok(());}
                let list=env.call_method(set,"valuesOf","(Ljava/lang/String;)Ljava/util/List;",&[(&key).into()])?.l()?;
                let values=strings(env,&list)?;
                let mut text_values=Vec::new();
                let mut needed=matches!(name,"help"|"version"|"showHidden"|"arguments_file");
                for raw in values {
                    let key=env.new_string(&raw)?;
                    let pair=env.call_method(tags,"getTaggedOptionForSurrogate","(Ljava/lang/String;)Lorg/apache/commons/lang3/tuple/Pair;",&[(&key).into()])?.l()?;
                    if !pair.is_null() {
                        let tag=env.call_method(&pair,"getLeft","()Ljava/lang/Object;",&[])?.l()?;
                        let v=env.call_method(&pair,"getRight","()Ljava/lang/Object;",&[])?.l()?;
                        let parsed=env.call_static_method("org/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument","of","(Ljava/lang/String;Ljava/lang/String;)Lorg/broadinstitute/barclay/argparser/TaggedArgumentParser$ParsedArgument;",&[(&key).into(),(&tag).into()])?.l()?;
                        let mut suffix=format!(":{}",text(env,&parsed,"getName")?);
                        let attrs=env.call_method(&parsed,"keyValueMap","()Ljava/util/Map;",&[])?.l()?;
                        let entries=env.call_method(&attrs,"entrySet","()Ljava/util/Set;",&[])?.l()?;
                        let seq=env.call_static_method("java/util/List","copyOf","(Ljava/util/Collection;)Ljava/util/List;",&[(&entries).into()])?.l()?;
                        for e in strings(env,&seq)?{suffix.push(',');suffix.push_str(&e);}
                        text_values.push(format!("--{name}{suffix} {}{suffix}",text(env,&v,"toString")?));
                        needed=true;
                    } else {
                        let expands=mode.expands_integer_list(name)
                            || (name == "variant" && fields.iter().any(|f| f.name == name && f.kind == "String" && matches!(f.cardinality, Cardinality::ManyOptional)))
                            || matches!(name, "contamination-table" | "tumor-segmentation" | "orientation-bias-artifact-priors")
                            || matches!(name,"founder-id"|"debug-read-name"|"flow-order-for-annotations"|"annotation"|"annotations-to-exclude"|"annotation-group"|"keep-specific-combined-raw-annotation"|"input"|"read-index"|"resource"|"snp-tranche"|"indel-tranche") || fields.iter().find(|f|f.name==name).is_some_and(|f|matches!(f.cardinality,Cardinality::ReadFilter(ReadFilterField{expand:true,..})));
                        if expands && (raw.ends_with(".list")||raw.ends_with(".args")) {needed=true;}
                        text_values.push(format!("--{name} {raw}"));
                    }
                }
                if needed {self.0.insert(name,text_values);}
                Ok(())
            })?;
        }
        Ok(())
    }
}

fn displayValue(env: &mut JNIEnv, kind: &str, value: &str) -> HtsResult<String> {
    let cl = match kind {
        "Boolean" => "java/lang/Boolean",
        "Integer" => "java/lang/Integer",
        "Double" => "java/lang/Double",
        "Float" => "java/lang/Float",
        _ => return Ok(value.to_owned()),
    };
    let raw = env.new_string(value)?;
    let obj = env.call_static_method(
        cl,
        "valueOf",
        format!("(Ljava/lang/String;)L{cl};"),
        &[(&raw).into()],
    );
    match obj {
        Ok(v) => text(env, &v.l()?, "toString"),
        Err(_) if env.exception_check()? => {
            env.exception_clear()?;
            Ok(value.to_owned())
        }
        Err(e) => Err(e.into()),
    }
}
pub(crate) fn getCommandLine(
    env: &mut JNIEnv,
    tool_name: &str,
    declarations: &[(&str, &str)],
    fields: &[Argument],
    config: &crate::gatk_config::GATKConfig,
    explicit: &[(&Argument, Vec<String>)],
    display: &crate::command_line_program::ArgumentDisplay,
) -> HtsResult<String> {
    let mut set = Vec::new();
    let mut defaults = Vec::new();
    let active = explicit
        .iter()
        .filter(|(a, _)| matches!(a.name, "read-filter" | "inverted-read-filter"))
        .flat_map(|(_, vs)| vs.iter())
        .collect::<Vec<_>>();
    for &(name, default) in declarations {
        let field = fields.iter().find(|a| a.name == name);
        if field.is_none() && !matches!(name, "help" | "version" | "arguments_file" | "showHidden")
        {
            continue;
        }
        if let Some(Argument {
            cardinality: Cardinality::ReadFilter(meta),
            ..
        }) = field
        {
            if meta
                .owner
                .is_some_and(|owner| !active.iter().any(|v| v.as_str() == owner))
            {
                continue;
            }
        }
        let declared = explicit.iter().find(|(f, _)| f.name == name);
        if let Some(rendered) = display.0.get(name) {
            set.push(rendered.join(" "));
        } else if let Some((field, values)) = declared {
            let mut terms = Vec::new();
            let effective = if matches!(
                name,
                "read-name" | "library" | "platform-filter-name" | "black-listed-lanes" | "sample"
            ) {
                let class = if name == "sample" {
                    "java/util/HashSet"
                } else {
                    "java/util/LinkedHashSet"
                };
                let set = env.new_object(class, "()V", &[])?;
                for v in values {
                    let v = env.new_string(v)?;
                    env.call_method(&set, "add", "(Ljava/lang/Object;)Z", &[(&v).into()])?;
                    env.delete_local_ref(v)?;
                }
                let list = env.new_object(
                    "java/util/ArrayList",
                    "(Ljava/util/Collection;)V",
                    &[(&set).into()],
                )?;
                strings(env, &list)?
            } else {
                values.clone()
            };
            for v in &effective {
                terms.push(format!("--{name} {}", displayValue(env, field.kind, v)?));
            }
            set.push(terms.join(" "));
        } else if default != "null" {
            let val = match name {
                "cloud-prefetch-buffer" => config.get("cloudPrefetchBuffer"),
                "cloud-index-prefetch-buffer" => config.get("cloudIndexPrefetchBuffer"),
                "gcs-max-retries" => config.get("gcsMaxRetries"),
                "gcs-project-for-requester-pays" => config.get("gcsProjectForRequesterPays"),
                "create-output-bam-index" => {
                    if config.createOutputBamIndex() {
                        "true"
                    } else {
                        "false"
                    }
                }
                "output-cram-version" => config.outputCramVersion(),
                _ => default,
            };
            defaults.push(format!("--{name} {val}"));
        }
    }
    let mut result = tool_name.to_owned();
    for group in [set, defaults] {
        let content = group.join(" ");
        if !content.is_empty() {
            result.push(' ');
            result.push_str(&content);
        }
    }
    Ok(result)
}

pub(crate) type ScalarPaths = BTreeMap<&'static str, jni::objects::GlobalRef>;

/// Shared command-line lifecycle for scalar tools that inherit CommandLineProgram.
pub(crate) trait ScalarCommand: Default {
    const EXPERIMENTAL: bool;
    const TOOL: &'static str;
    const OWNER: &'static str;
    const SUMMARY: &'static str;
    const FIELDS: &'static [Argument];
    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, value: Option<String>) -> HtsResult<()>;
    // Most scalar tools consume only the raw path. Tools displaying a
    // GATKPath also need the original tag and attributes for toString().
    fn bind_path(
        &mut self,
        env: &mut JNIEnv,
        field: &Argument,
        value: Option<String>,
        _path: Option<jni::objects::GlobalRef>,
    ) -> HtsResult<()> {
        self.bind(env, field, value)
    }
    fn validate(&self) -> HtsResult<()>;
    fn execute(&mut self, env: &mut JNIEnv) -> HtsResult<Option<i32>>;
}
struct CommonOptions {
    quiet: bool,
    tmp_dir: Option<String>,
    retries: i32,
    payer: Option<String>,
    verbosity: Option<String>,
    jdk_deflater: bool,
    jdk_inflater: bool,
}
impl CommonOptions {
    fn parse<T: ScalarCommand>(
        env: &mut JNIEnv,
        config: &crate::gatk_config::GATKConfig,
        values: Vec<(&Argument, Vec<String>)>,
        mut paths: ScalarPaths,
    ) -> HtsResult<(Self, T)> {
        let mut options = Self {
            quiet: false,
            tmp_dir: None,
            retries: config.gcsMaxRetries(),
            payer: Some(config.gcsProjectForRequesterPays().to_owned()),
            verbosity: Some("INFO".into()),
            jdk_deflater: false,
            jdk_inflater: false,
        };
        let mut tool = T::default();
        for (field, values) in values {
            if field.kind != "GATKPath" {
                validateGATKPaths(env, field, &values)?;
            }
            let val = values.into_iter().next();
            let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                // Main applies this configuration before Barclay binds the command fields.
                arg::GATK_CONFIG_FILE_OPTION => {}
                arg::QUIET_NAME => options.quiet = flag,
                arg::TMP_DIR_NAME => options.tmp_dir = val,
                arg::USE_JDK_INFLATER_LONG_NAME => options.jdk_inflater = flag,
                arg::USE_JDK_DEFLATER_LONG_NAME => options.jdk_deflater = flag,
                arg::VERBOSITY_NAME => options.verbosity = verbosityValue(env, field, val.as_deref())?,
                arg::NIO_MAX_REOPENS_LONG_NAME => options.retries = integerValue(env, field, val.as_deref())?,
                arg::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME => options.payer = val,
                _ if field.kind == "GATKPath" => {
                    tool.bind_path(env, field, val, paths.remove(field.name))?
                }
                _ => tool.bind(env, field, val)?,
            }
        }
        tool.validate()?;
        Ok((options, tool))
    }
}

pub(crate) fn system_line(env: &mut JNIEnv, field: &str, msg: &str) -> HtsResult<()> {
    let stream = env
        .get_static_field("java/lang/System", field, "Ljava/io/PrintStream;")?
        .l()?;
    let s = env.new_string(msg)?;
    env.call_method(stream, "println", "(Ljava/lang/String;)V", &[(&s).into()])?;
    Ok(())
}
fn usage<T: ScalarCommand>(
    env: &mut JNIEnv,
    config: &crate::gatk_config::GATKConfig,
) -> HtsResult<String> {
    let text = getUsage(env, T::TOOL, T::SUMMARY, config, T::FIELDS, None)?;
    if !T::EXPERIMENTAL {
        return Ok(text);
    }
    Ok(format!(
        "\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n{text}"
    ))
}
fn instanceMain<T: ScalarCommand>(
    env: &mut JNIEnv,
    raw: Vec<String>,
    embedded: bool,
) -> HtsResult<()> {
    let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
    let visible = !embedded || crate::main_program::discoverProgramPackage(env)?;
    if raw
        .iter()
        .any(|v| matches!(v.as_str(), "-version" | "--version"))
    {
        return crate::main_program::print_version_to_system_out(env);
    }
    if !visible {
        return crate::main_program::unknownCommandInEmptyPackage(env, T::TOOL);
    }
    crate::logging_utils::initialize(env)?;
    let mut paths = ScalarPaths::new();
    let options = match crate::barclay_scalar::parse(env, T::FIELDS, raw, &mut paths) {
        Ok(ParsedArguments::Help) => {
            let help = usage::<T>(env, &config)?;
            let err = env
                .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
                .l()?;
            let text = env.new_string(help)?;
            env.call_method(err, "print", "(Ljava/lang/String;)V", &[(&text).into()])?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(ParsedArguments::Version) => {
            let version = crate::runtime_utils::getVersion(env)?;
            system_line(env, "err", &format!("Version:{version}"))?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(ParsedArguments::Values(values, _)) => CommonOptions::parse::<T>(env, &config, values, paths),
        Err(e) => Err(e),
    };
    let (options, mut tool) = match options {
        Err(e @ crate::reference_types::DetailedFailure(1, _, _)) => {
            let help = usage::<T>(env, &config)?;
            system_line(env, "err", &help)?;
            return Err(e);
        }
        other => other?,
    };
    let start = now(env)?;
    let level = options.verbosity.as_deref().unwrap_or("");
    crate::logging_utils::setLoggingLevel(env, level)?;
    instanceMainPostParseArgs(
        env,
        T::OWNER,
        options.tmp_dir.as_deref(),
        options.jdk_deflater,
        options.jdk_inflater,
    )?;
    crate::bucket_utils::setGlobalNIODefaultOptions(
        env,
        options.retries,
        options.payer.as_deref(),
    )?;
    if !options.quiet {
        if let Err(e) = printStartupMessage(
            env,
            T::OWNER,
            &start,
            options.retries,
            options.payer.as_deref(),
            level,
            &config,
        ) {
            if crate::reference_types::exception_if(env, "java/lang/Exception")?.is_none() {
                return Err(e);
            }
        }
    }
    if T::EXPERIMENTAL {
        warnOnToolStatus(env, T::OWNER, T::TOOL, ToolStatus::Experimental)?;
    }
    let result = tool
        .execute(env)
        .map_err(|error| commandLineException(env, error));
    let done = if options.quiet {
        Ok(())
    } else {
        printCompletion(env, T::OWNER, &start)
    };
    let value = result?;
    done?;
    if let Some(result) = value {
        system_line(env, "out", &format!("Tool returned:\n{result}"))?;
    }
    Ok(())
}
pub(crate) fn runScalarCommand<T: ScalarCommand>(env: &mut JNIEnv, args:&[std::ffi::OsString]) -> std::process::ExitCode {
    match run_command_in_jvm(env,args,false,instanceMain::<T>){
        Ok(code)=>code,
        Err(failure)=>{eprintln!("{}",failure.1);std::process::ExitCode::from(failure.0)}
    }
}
pub(crate) fn commandLineCallerSites() -> [crate::java_stack_trace::Site; 4] {
    use crate::java_stack_trace::Site;
    const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    const MAIN: &str = "org.broadinstitute.hellbender.Main";
    [
        Site::new(PROGRAM, "instanceMain", "CommandLineProgram.java", 222),
        Site::new(MAIN, "runCommandLineProgram", "Main.java", 166),
        Site::new(MAIN, "mainEntry", "Main.java", 209),
        Site::new(MAIN, "main", "Main.java", 306),
    ]
}
pub(crate) fn runToolException(env: &mut JNIEnv, error: Failure, run_line: i32) -> Failure {
    crate::java_stack_trace::diagnostic(env, error, &runToolSites(run_line))
}
pub(crate) fn runToolSites(run_line: i32) -> [crate::java_stack_trace::Site; 6] {
    use crate::java_stack_trace::Site;
    const PROGRAM: &str = "org.broadinstitute.hellbender.cmdline.CommandLineProgram";
    let [instance_main, run_program, entry, main] = commandLineCallerSites();
    [
        Site::new(PROGRAM, "runTool", "CommandLineProgram.java", run_line),
        Site::new(PROGRAM, "instanceMainPostParseArgs", "CommandLineProgram.java", 203),
        instance_main, run_program, entry, main,
    ]
}

/// CommandLineProgram lifecycle for tools with a collection of input Files and one output.
/// The tool owns the ordered collection's semantics (List or Set) and its doWork method.
pub(crate) mod file_collection {
    use crate::command_line_program::{self as program, Argument};
    use crate::reference_types::{exception_if, Failure, HtsResult};
    use jni::{objects::JObject, JNIEnv};
    use std::process::ExitCode;

    pub(crate) trait AdditionalOptions: Default {
        const USE_CALLER_SCOPE: bool = false;

        fn bind(&mut self, _env: &mut JNIEnv, _field: &Argument, _value: Option<&str>) -> HtsResult<()> {
            Ok(())
        }
    }

    impl AdditionalOptions for () {}

    pub(crate) struct FileCollectionProgram<T = ()> {
        pub tool: &'static str,
        pub owner: &'static str,
        /// The first argument is a required file or file collection.
        pub fields: &'static [Argument],
        pub doWork: fn(&mut JNIEnv, &Options<T>) -> HtsResult<&'static str>,
    }

    pub(crate) struct Options<T = ()> {
        pub additional: T,
        missing_input: bool,
        missing_output: bool,
        pub input: Vec<String>,
        pub output: Option<String>,
        quiet: bool,
        tmp_dir: Option<String>,
        retries: i32,
        payer: Option<String>,
        verbosity: Option<String>,
        jdk_deflater: bool,
        jdk_inflater: bool,
    }
    impl<T: AdditionalOptions> Options<T> {
        fn new(config: &crate::gatk_config::GATKConfig) -> Self {
            Self {
                missing_input: true,
                missing_output: true,
                additional: T::default(),
                input: Vec::new(),
                output: None,
                quiet: false,
                tmp_dir: None,
                retries: config.gcsMaxRetries(),
                payer: Some(config.gcsProjectForRequesterPays().to_owned()),
                verbosity: Some("INFO".into()),
                jdk_deflater: false,
                jdk_inflater: false,
            }
        }

        fn bind(&mut self, env: &mut JNIEnv, input_name: &str, field: &Argument, values: Vec<String>) -> HtsResult<()> {
            program::validateGATKPaths(env, field, &values)?;
            if field.name == input_name {
                self.missing_input = false;
                self.input = values;
                return Ok(());
            }
            let val = values.into_iter().next();
            let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
            match field.name {
                "output" => {
                    // Barclay checks presence here. Explicit null reaches the
                    // original File consumer at its normal point in doWork.
                    self.missing_output = false;
                    self.output = val;
                }
                "QUIET" => self.quiet = flag,
                "tmp-dir" => self.tmp_dir = val,
                "use-jdk-inflater" => self.jdk_inflater = flag,
                "use-jdk-deflater" => self.jdk_deflater = flag,
                "verbosity" => {
                    self.verbosity = program::verbosityValue(env, field, val.as_deref())?
                }
                "gcs-max-retries" => {
                    self.retries = crate::variant_walker::arguments::integer(
                        env, field.name, val.as_deref().unwrap_or("null"),
                    )?;
                }
                "gcs-project-for-requester-pays" => self.payer = val,
                _ => self.additional.bind(env, field, val.as_deref())?,
            }
            Ok(())
        }

        pub(crate) fn output_file<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
            match self.output.as_deref() {
                Some(path) => file(env, path),
                None => Ok(JObject::null()),
            }
        }

        fn validate(self, input_name: &str, scalar: bool) -> HtsResult<Self> {
            for (name, missing) in [
                (input_name, if scalar { self.missing_input } else { self.input.is_empty() }),
                ("output", self.missing_output),
            ] {
                if missing {
                    let position = if name == input_name && !scalar {
                        program::ArgumentExceptionSite::MissingCollection
                    } else {
                        program::ArgumentExceptionSite::Missing
                    };
                    return Err(position.error(Failure(
                        1,
                        format!("Argument {name} was missing: Argument '{name}' is required"),
                    )));
                }
            }
            Ok(self)
        }
    }

    pub(crate) fn file<'j>(env: &mut JNIEnv<'j>, name: &str) -> HtsResult<JObject<'j>> {
        let value = env.new_string(name)?;
        Ok(env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&value).into()])?)
    }

    impl<T: AdditionalOptions> FileCollectionProgram<T> {
        fn instanceMain(
            &self,
            env: &mut JNIEnv,
            raw: Vec<String>,
            embedded: bool,
        ) -> HtsResult<()> {
            let owner = self.owner;
            let config =
                crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
            let visible = !embedded || crate::main_program::discoverProgramPackage(env)?;
            if raw
                .iter()
                .any(|v| matches!(v.as_str(), "-version" | "--version"))
            {
                return program::system_line(env,"out","The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
            }
            if !visible {
                return crate::main_program::unknownCommandInEmptyPackage(env, self.tool);
            }
            crate::logging_utils::initialize(env)?;
            let input = self.fields[0].name;
            let mut options = Options::<T>::new(&config);
            let parsed = program::parseTarget(
                env,
                self.fields,
                raw,
                program::ArgumentTarget::Bind(&mut |env, field, values| {
                    options.bind(env, input, field, values)
                }),
            );
            let options = match parsed {
                Ok(program::ParsedArguments::Help) => {
                    program::print_usage(env, self.tool, "help")?;
                    return program::system_line(env, "out", "Tool returned:\n0");
                }
                Ok(program::ParsedArguments::Version) => {
                    let version = crate::runtime_utils::getVersion(env)?;
                    program::system_line(env, "err", &format!("Version:{version}"))?;
                    return program::system_line(env, "out", "Tool returned:\n0");
                }
                Ok(program::ParsedArguments::Values(..)) => options.validate(
                    input, matches!(self.fields[0].cardinality, program::Cardinality::Required),
                ),
                Err(e) => Err(e),
            };
            let options = match options {
                Err(e) if e.0 == 1 => {
                    program::print_usage(env, self.tool, "usage")?;
                    return Err(e);
                }
                other => other?,
            };
            let start = program::now(env)?;
            let level = options.verbosity.as_deref().unwrap_or("");
            crate::logging_utils::setLoggingLevel(env, level)?;
            program::instanceMainPostParseArgs(
                env,
                owner,
                options.tmp_dir.as_deref(),
                options.jdk_deflater,
                options.jdk_inflater,
            )?;
            crate::bucket_utils::setGlobalNIODefaultOptions(
                env,
                options.retries,
                options.payer.as_deref(),
            )?;
            if !options.quiet {
                if let Err(e) = program::printStartupMessage(
                    env,
                    owner,
                    &start,
                    options.retries,
                    options.payer.as_deref(),
                    level,
                    &config,
                ) {
                    if exception_if(env, "java/lang/Exception")?.is_none() {
                        return Err(e);
                    }
                }
            }
            program::toolInfo(env, owner, "Initializing engine")?;
            program::toolInfo(env, owner, "Done initializing engine")?;
            // Wrap exceptions with their callers before the JDK renders a nested
            // cause, so it can count and elide the shared suffix correctly.
            let scope = T::USE_CALLER_SCOPE.then(|| {
                let mut sites = program::runToolSites(150);
                sites.reverse();
                crate::java_stack_trace::CallerScope::enter(&sites)
            });
            let result = (self.doWork)(env, &options);
            drop(scope);
            let result = result.map_err(|mut error| {
                if T::USE_CALLER_SCOPE && error.0 == 2 {
                    return error;
                }
                if let Some(trace) = error.2.as_mut() {
                    *trace =
                        program::runToolException(env, Failure(3, std::mem::take(trace)), 150).1;
                } else if error.0 == 3 {
                    return program::runToolException(env, error, 150);
                }
                error
            });
            program::toolInfo(env, owner, "Shutting down engine")?;
            let done = if options.quiet {
                Ok(())
            } else {
                program::printCompletion(env, owner, &start)
            };
            let message = result?;
            done?;
            program::system_line(env, "out", &format!("Tool returned:\n{message}"))
        }
        pub(crate) fn run_os(&self, args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
            match crate::htsjdk_io::variant_command().and_then(|mut worker| {
                worker
                    .arg(self.tool)
                    .args(args)
                    .status()
                    .map_err(|e| e.to_string())
            }) {
                Ok(status) => ExitCode::from(
                    status
                        .code()
                        .and_then(|code| code.try_into().ok())
                        .unwrap_or(1),
                ),
                Err(error) => {
                    eprintln!("{error}");
                    ExitCode::FAILURE
                }
            }
        }

        pub(crate) fn run_worker_os(
            &self,
            env: &mut JNIEnv,
            args: &[std::ffi::OsString],
        ) -> ExitCode {
            program::run_command_in_jvm(env, args, false, |env, raw, embedded| {
                self.instanceMain(env, raw, embedded)
            })
            .unwrap_or_else(
                |crate::reference_types::DetailedFailure(code, msg, _)| {
                    eprintln!("{msg}");
                    ExitCode::from(code)
                },
            )
        }
    }
}

// After read-filter resolution Barclay keeps only the enabled conditional
// sections. Preserve the locked release text and its ordering verbatim.
pub(crate) fn print_enabled_usage(env: &mut JNIEnv, tool: &str, enabled: &[String]) -> HtsResult<()> {
    print_enabled_plugin_usage(env, tool, enabled)
}

pub(crate) fn print_enabled_plugin_usage(
    env: &mut JNIEnv,
    tool: &str,
    enabled: &[String],
) -> HtsResult<()> {
    print_plugin_usage(env, tool, enabled, "help")
}

fn print_plugin_usage(env: &mut JNIEnv, tool: &str, enabled: &[String], kind: &str) -> HtsResult<()> {
    const FILTERS: &str = "Conditional Arguments for readFilter:\n\n";
    const ANNOTATIONS: &str = "Conditional Arguments for annotation:\n\n";
    let bytes = usage_bytes(env, tool, kind)?;
    let help = std::str::from_utf8(&bytes).map_err(|e| Failure(3, e.to_string()))?;
    let Some((base, filters)) = help.split_once(FILTERS) else {
        return print_usage(env, tool, "usage");
    };
    // Barclay prints each heading once, only when a retained plugin has
    // arguments. Process both sections independently in release order.
    let mut output = String::new();
    if let Some((text, annotations)) = base.split_once(ANNOTATIONS) {
        output.push_str(text);
        append_enabled_section(&mut output, ANNOTATIONS, annotations, enabled);
    } else {
        output.push_str(base);
    }
    append_enabled_section(&mut output, FILTERS, filters, enabled);
    eprintln!("{output}");
    Ok(())
}

/// The locked help contains the release's full read-filter inventory. For a
/// restricted package scan, use Barclay to reflow the discovered names, retaining
/// only argument groups owned by the discovered (and, after validation, enabled) filters.
#[cfg(feature = "jdk-math")]
fn print_configured_read_filter_usage(
    env: &mut JNIEnv,
    tool: &str,
    kind: &str,
    config: &crate::gatk_config::GATKConfig,
    enabled: Option<&[String]>,
) -> HtsResult<()> {
    const HEADING: &str = "Conditional Arguments for readFilter:\n\n";
    let bytes = usage_bytes(env, tool, kind)?;
    let help = std::str::from_utf8(&bytes).map_err(|e| Failure(3, e.to_string()))?;
    let (base, sections) = help.split_once(HEADING).unwrap_or((help, ""));
    let field = crate::default_gatk_read_filter_argument_collection::userEnabledReadFilterNames;
    let block = env.with_local_frame(24, |env| -> HtsResult<String> {
        let (parser, _, _) = getCommandLineParser(env, &[])?;
        let definitions = env.call_method(
            &parser, "getNamedArgumentDefinitions", "()Ljava/util/List;", &[],
        )?.l()?;
        let formatter = env.call_method(
            &definitions, "get", "(I)Ljava/lang/Object;", &[0.into()],
        )?.l()?;
        render(env, &formatter, "WellformedReadFilter", config, &field, &[])
    })?;
    let label = format!("--{},-{} ", field.name, field.short);
    let mut output = String::with_capacity(base.len());
    let mut lines = base.split_inclusive('\n').peekable();
    while let Some(line) = lines.next() {
        if line.starts_with(label.as_str()) {
            output.push_str(block.trim_end_matches('\n'));
            output.push('\n');
            while lines.next_if(|next| next.starts_with(' ')).is_some() {}
        } else {
            output.push_str(line);
        }
    }
    let owners = config.discoveredReadFilters().into_iter()
        .filter(|owner| enabled.is_none_or(|names| names.iter().any(|s| s.as_str() == *owner)))
        .map(str::to_owned)
        .collect::<Vec<_>>();
    append_enabled_section(&mut output, HEADING, sections, &owners);
    eprint!("{output}");
    Ok(())
}

fn append_enabled_section(output: &mut String, heading: &str, sections: &str, enabled: &[String]) {
    let start = output.len();
    let mut active = false;
    for line in sections.split_inclusive('\n') {
        if let Some(owner) = line
            .strip_prefix("Valid only if \"")
            .and_then(|s| s.strip_suffix("\" is specified:\n"))
        {
            active = enabled.iter().any(|name| name == owner);
        }
        if active {
            if output.len() == start {
                output.push_str(heading);
            }
            output.push_str(line);
        }
    }
}
