//! ConfigFactory's GATK property sources and system-property policy; OWNER supplies file loaders and variable expansion.
#![allow(non_snake_case)]
use crate::{
    gatk_config::{FieldKind, GATKConfig, FIELDS},
    reference_types::{Failure, HtsResult},
};
use jni::{
    objects::{JObject, JString},
    JNIEnv,
};

const OWNER: &str = "org/aeonbits/owner/ConfigFactory";
const DEFAULT_RESOURCE: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/utils/config/GATKConfig.properties"
));
const FILE_VARIABLE: &str = "GATKConfig.pathToGatkConfig";
const RESOURCE_VARIABLE: &str = "GATKConfig.classPathToGatkConfig";

pub(crate) fn getConfigFilenameFromArgs(args: &[String]) -> HtsResult<Option<&str>> {
    if let Some(i) = args.iter().position(|s| s == "--gatk-config-file") {
        return args.get(i+1).filter(|s|!s.starts_with('-')).map(|s|Some(s.as_str())).ok_or_else(||Failure(2,"Bad input: ERROR: Configuration file not given after config file option specified: --gatk-config-file".into()));
    }
    Ok(None)
}
fn optional_string(env: &mut JNIEnv, value: JObject) -> HtsResult<Option<String>> {
    if value.is_null() {
        return Ok(None);
    }
    let s = JString::from(value);
    let raw: String = env.get_string(&s)?.into();
    Ok(Some(raw))
}
fn variable(env: &mut JNIEnv, key: &str) -> HtsResult<Option<String>> {
    let name = env.new_string(key)?;
    for (class, method) in [
        ("java/lang/System", "getenv"),
        ("java/lang/System", "getProperty"),
        (OWNER, "getProperty"),
    ] {
        let value = env
            .call_static_method(
                class,
                method,
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&name).into()],
            )?
            .l()?;
        if let Some(value) = optional_string(env, value)? {
            return Ok(Some(value));
        }
    }
    Ok(None)
}
fn loadURI(
    env: &mut JNIEnv,
    loaders: &JObject,
    properties: &JObject,
    uri: &JObject,
) -> HtsResult<()> {
    // LoadPolicy.MERGE ignores unreachable sources and proceeds to the next source.
    if let Err(e) = env.call_method(
        loaders,
        "load",
        "(Ljava/util/Properties;Ljava/net/URI;)V",
        &[properties.into(), uri.into()],
    ) {
        if env.exception_check()? {
            let throwable = env.exception_occurred()?;
            env.exception_clear()?;
            if env.is_instance_of(&throwable, "java/io/IOException")? {
                return Ok(());
            }
            env.throw(throwable)?;
        }
        return Err(e.into());
    }
    Ok(())
}
fn loadFile(env: &mut JNIEnv, loaders: &JObject, properties: &JObject, raw: &str) -> HtsResult<()> {
    let name = env.new_string(raw)?;
    let file = env.new_object("java/io/File", "(Ljava/lang/String;)V", &[(&name).into()])?;
    let uri = env
        .call_method(file, "toURI", "()Ljava/net/URI;", &[])?
        .l()?;
    loadURI(env, loaders, properties, &uri)
}
fn prepare<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    let US = env
        .get_static_field("java/util/Locale", "US", "Ljava/util/Locale;")?
        .l()?;
    env.call_static_method(
        "java/util/Locale",
        "setDefault",
        "(Ljava/util/Locale;)V",
        &[(&US).into()],
    )?;
    let props = env.new_object("java/util/Properties", "()V", &[])?;
    for field in FIELDS {
        let key = env.new_string(field.key)?;
        let val = env.new_string(field.default)?;
        env.call_method(
            &props,
            "setProperty",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/Object;",
            &[(&key).into(), (&val).into()],
        )?;
    }
    let loaders = env.new_object("org/aeonbits/owner/LoadersManager", "()V", &[])?;
    let classpath_source = env.byte_array_from_slice(DEFAULT_RESOURCE)?;
    let stream = env.new_object(
        "java/io/ByteArrayInputStream",
        "([B)V",
        &[(&classpath_source).into()],
    )?;
    env.call_method(
        &props,
        "load",
        "(Ljava/io/InputStream;)V",
        &[(&stream).into()],
    )?;
    loadFile(env, &loaders, &props, "GATKConfig.properties")?;
    if let Some(raw) = variable(env, RESOURCE_VARIABLE)?.filter(|s| !s.is_empty()) {
        let name = env.new_string(&raw)?;
        let url = env
            .call_static_method(
                "java/lang/ClassLoader",
                "getSystemResource",
                "(Ljava/lang/String;)Ljava/net/URL;",
                &[(&name).into()],
            )?
            .l()?;
        if !url.is_null() {
            let uri = env
                .call_method(url, "toURI", "()Ljava/net/URI;", &[])?
                .l()?;
            loadURI(env, &loaders, &props, &uri)?;
        } else if raw == "org/broadinstitute/hellbender/utils/config/GATKConfig.properties" {
            env.call_method(&stream, "reset", "()V", &[])?;
            env.call_method(
                &props,
                "load",
                "(Ljava/io/InputStream;)V",
                &[(&stream).into()],
            )?;
        }
    }
    if let Some(raw) = variable(env, FILE_VARIABLE)?.filter(|s| !s.is_empty()) {
        loadFile(env, &loaders, &props, &raw)?;
    }
    Ok(props)
}
pub(crate) fn initializeConfigurationsFromCommandLineArgs(
    env: &mut JNIEnv,
    args: &[String],
) -> HtsResult<GATKConfig> {
    let requested = getConfigFilenameFromArgs(args)?;
    if let Some(raw) = requested {
        let key = env.new_string(FILE_VARIABLE)?;
        let name = env.new_string(raw)?;
        env.call_static_method(
            OWNER,
            "setProperty",
            "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into(), (&name).into()],
        )?;
    }
    // GATK's ConfigCache is keyed by the config interface. The first assembled
    // configuration is reused by subsequent tools in the same JVM.
    static CONFIG: std::sync::Mutex<Option<GATKConfig>> = std::sync::Mutex::new(None);
    let mut cached = CONFIG.lock().map_err(|e| e.to_string())?;
    if let Some(existing) = cached.as_ref() {
        injectSystemPropertiesFromConfig(env, existing)?;
        return Ok(existing.clone());
    }
    let props = prepare(env)?;
    let substitutor = env.new_object(
        "org/aeonbits/owner/StrSubstitutor",
        "(Ljava/util/Properties;)V",
        &[(&props).into()],
    )?;
    let mut values = std::collections::BTreeMap::new();
    for field in FIELDS {
        let value = env.with_local_frame(10, |env| -> HtsResult<String> {
            let key = env.new_string(field.key)?;
            let raw = env
                .call_method(
                    &props,
                    "getProperty",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into()],
                )?
                .l()?;
            let expanded = env
                .call_method(
                    &substitutor,
                    "replace",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&raw).into()],
                )?
                .l()?;
            let raw = optional_string(env, expanded)?.unwrap_or_default();
            let converted = match field.kind {
                FieldKind::String=>raw,
                FieldKind::CustomBoolean=>{
                    let s=env.new_string(raw)?;
                    let trimmed=env.call_method(&s,"trim","()Ljava/lang/String;",&[])?.l()?;
                    env.call_static_method("java/lang/Boolean","parseBoolean","(Ljava/lang/String;)Z",&[(&trimmed).into()])?.z()?.to_string()
                }
                FieldKind::List=>{
                    let sep=env.new_string(",")?;let source=env.new_string(raw)?;
                    let tokenizer=env.new_object("org/aeonbits/owner/SplitAndTrimTokenizer","(Ljava/lang/String;)V",&[(&sep).into()])?;
                    let array=jni::objects::JObjectArray::from(env.call_method(tokenizer,"tokens","(Ljava/lang/String;)[Ljava/lang/String;",&[(&source).into()])?.l()?);
                    let mut items=Vec::new();
                    for i in 0..env.get_array_length(&array)?{let item=env.get_object_array_element(&array,i)?;items.push(optional_string(env,item)?.unwrap_or_default());}
                    items.join(", ")
                }
                FieldKind::Boolean|FieldKind::Integer=>{
                    let class=match field.kind{FieldKind::Integer=>"java/lang/Integer",_=>"java/lang/Boolean"};
                    let ty=env.get_static_field(class,"TYPE","Ljava/lang/Class;")?.l()?;
                    let s=env.new_string(raw)?;
                    let convert=|env:&mut JNIEnv<'_>,name:&str|->HtsResult<Option<String>>{
                        let converter=env.get_static_field("org/aeonbits/owner/Converters",name,"Lorg/aeonbits/owner/Converters;")?.l()?;
                        let result=env.call_method(converter,"tryConvert","(Ljava/lang/reflect/Method;Ljava/lang/Class;Ljava/lang/String;)Ljava/lang/Object;",&[(&JObject::null()).into(),(&ty).into(),(&s).into()])?.l()?;
                        if env.is_instance_of(&result,"org/aeonbits/owner/Converters$SpecialValue")?{Ok(None)}else{Ok(Some(crate::reference_types::text(env,&result,"toString")?))}
                    };
                    // GATK's ordinary primitive fields have no OWNER converter annotation.
                    // OWNER tries its JavaBeans property editor, then its primitive converter.
                    match convert(env,"PROPERTY_EDITOR")? {
                        Some(value)=>value,
                        None=>convert(env,"PRIMITIVE")?.ok_or_else(||Failure(3,format!("No OWNER primitive conversion for {}",field.key)))?,
                    }
                }
            };
            Ok(converted)
        })?;
        values.insert(field.key, value);
    }
    let config = GATKConfig { values };
    injectSystemPropertiesFromConfig(env, &config)?;
    *cached = Some(config.clone());
    Ok(config)
}
fn injectSystemPropertiesFromConfig(env: &mut JNIEnv, config: &GATKConfig) -> HtsResult<()> {
    for field in FIELDS.iter().filter(|f| f.system) {
        env.with_local_frame(5, |env| -> HtsResult<()> {
            let key = env.new_string(field.key)?;
            let prior = env
                .call_static_method(
                    "java/lang/System",
                    "getProperty",
                    "(Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into()],
                )?
                .l()?;
            if prior.is_null() {
                let val = env.new_string(config.get(field.key))?;
                env.call_static_method(
                    "java/lang/System",
                    "setProperty",
                    "(Ljava/lang/String;Ljava/lang/String;)Ljava/lang/String;",
                    &[(&key).into(), (&val).into()],
                )?;
            }
            Ok(())
        })?;
    }
    Ok(())
}
pub(crate) fn logConfigFields(env: &mut JNIEnv, config: &GATKConfig) -> HtsResult<()> {
    const NAME: &str = "org.broadinstitute.hellbender.utils.config.ConfigFactory";
    crate::logging_utils::log(env, NAME, "debug", "Configuration file values: ")?;
    for field in FIELDS {
        let val = config.get(field.key);
        let display = if matches!(field.kind, FieldKind::List) {
            format!("[{val}]")
        } else {
            val.to_owned()
        };
        crate::logging_utils::log(
            env,
            NAME,
            "debug",
            &format!("\t{} = {}", field.key, display),
        )?;
    }
    Ok(())
}
