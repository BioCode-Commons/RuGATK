//! ConfigFactory.java. Local properties used by SAMWriterReadWalker.
//! A command scope owns the settings until its readers and writers close.
#![allow(non_snake_case)]
use crate::{
    custom_boolean_converter::CustomBooleanConverter,
    failure::{Failure, HtsResult},
    gatk_config::{ConfigValue, Field, FieldKind, GATKConfig, FIELDS},
    resource::{Resource, DEFAULT_GATK_CONFIG},
    system_property::SystemProperty,
};
use rupicard_jdk::java::{
    lang::{integer::parseInt, j_str::JStr},
    util::properties::{LoadError, Properties},
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use std::{cell::RefCell, collections::BTreeMap, ffi::OsStr, fs::File, path::{Path, PathBuf}, rc::Rc};

const DEFAULT_RESOURCE: Resource<'static> = Resource::new(DEFAULT_GATK_CONFIG, None);
pub(crate) use crate::standard_argument_definitions::GATK_CONFIG_FILE_OPTION;

thread_local! {
    static CURRENT: RefCell<Option<Rc<GATKConfig>>> = const { RefCell::new(None) };
}

pub(crate) struct Scope(Option<Rc<GATKConfig>>);

impl Drop for Scope {
    fn drop(&mut self) {
        CURRENT.with(|slot| slot.replace(self.0.take()));
    }
}

pub(crate) fn getGATKConfig() -> Option<Rc<GATKConfig>> {
    CURRENT.with(|slot| slot.borrow().clone())
}

/// ConfigFactory.getConfigMap exposes a LinkedHashMap. Visit only the
/// declared getters, in release order, without copying the underlying data.
pub(crate) fn getConfigMap(
    config: &GATKConfig,
    onlySystemProperties: bool,
) -> impl Iterator<Item = (&'static str, ConfigValue<'_>)> {
    FIELDS.iter()
        .filter(move |field| !onlySystemProperties || field.system)
        .map(move |field| (field.key, (field.getter)(config)))
}

/// The no-file path does not allocate a configuration at startup. Materialize
/// its release defaults only when the caller requests the DEBUG field list.
#[cold]
pub(crate) fn logConfigFields() {
    use crate::logging_utils::LoggingUtils;
    use ruhtsjdk::htsjdk::samtools::util::LogLevel;
    let config = getGATKConfig().unwrap_or_else(|| {
        let values = FIELDS.iter().map(|field| {
            let value = match field.kind {
                FieldKind::List => field.default.replace(',', ", "),
                _ => field.default.to_owned(),
            };
            (field.key, value)
        }).collect();
        Rc::new(GATKConfig { values })
    });
    LoggingUtils::logDuringParsing(LogLevel::DEBUG, "ConfigFactory", format_args!("Configuration file values: "));
    for (key, value) in getConfigMap(&config, false) {
        LoggingUtils::logDuringParsing(LogLevel::DEBUG, "ConfigFactory", format_args!("\t{key} = {value}"));
    }
}

fn getConfigFilenameFromArgs(args: &[impl AsRef<OsStr>]) -> HtsResult<Option<&str>> {
    let Some(idx) = args.iter().position(|s| s.as_ref() == "--gatk-config-file") else {
        return Ok(None);
    };
    if let Some(arg) = args.get(idx + 1) {
        let filename = arg.as_ref().to_str().ok_or("Invalid UTF-8 argument")?;
        if !filename.starts_with('-') {
            return Ok(Some(filename));
        }
    }
    Err(Failure(2, "Bad input: ERROR: Configuration file not given after config file option specified: --gatk-config-file".into()))
}

fn unsupported(option: &str) -> Failure {
    Failure(69, format!("Unsupported GATK configuration for the JVM-free SAM writer: {option}"))
}

fn load(props: &mut Properties, input: impl std::io::Read) -> HtsResult<()> {
    props.load(input).map_err(|e| match e {
        LoadError::MalformedUnicode =>
            Failure(3, r"java.lang.IllegalArgumentException: Malformed \uxxxx encoding.".into()),
        LoadError::Io(e) => Failure(3, format!("java.io.IOException: {e}")),
    })
}

// ConfigURIFactory expands the file: source before testing for existence.
// URI syntax errors have UTF-16 offsets. FileURLConnection unescapes the
// path, disregarding a URL query and fragment.
fn newURI(filename: &str) -> HtsResult<PathBuf> {
    let name = filename.replace('\\', "/");
    let uri = format!("file:{name}");
    let uriError = |msg: &str| Failure(3, format!(
        "java.lang.UnsupportedOperationException: Can't convert 'file:${{GATKConfig.pathToGatkConfig}}' to a valid URI\nCaused by: java.net.URISyntaxException: {msg}"
    ));
    let raw = name.split(['?', '#']).next().unwrap_or_default();
    let absolute = name.starts_with('/');
    if absolute {
        if let Some(idx) = raw.find(['[', ']']) {
            let offset = "file:".len() + raw[..idx].encode_utf16().count();
            return Err(uriError(&format!("Illegal character in path at index {offset}: {uri}")));
        }
    }
    // IOUtil also checks escapes, controls, spaces, and empty schemes.
    // A relative file: URI is opaque to java.net.URI, but its file URL
    // handler still resolves the name relative to the working directory.
    if let Err(e) = IOUtil::getPath(&uri) {
        let msg = e.getMessage();
        if msg.contains(" at index ") {
            return Err(if absolute { uriError(msg) } else {
                uriError(&msg.replacen("in path at index", "in opaque part at index", 1))
            });
        }
    }
    if raw.is_empty() || raw.starts_with("//") && !raw.starts_with("///") {
        return Err(unsupported("non-local configuration URI"));
    }
    if !raw.contains('%') {
        return Ok(PathBuf::from(raw));
    }
    let decoded = IOUtil::getPath(&format!("file:///{}", raw.trim_start_matches('/')))
        .map_err(|_| unsupported("configuration URI"))?;
    if absolute {
        Ok(decoded)
    } else {
        decoded.strip_prefix("/").map(Path::to_owned).map_err(|_| unsupported("relative configuration URI"))
    }
}

// OWNER selects the loader using URL.getFile() (query included, fragment
// excluded), before FileURLConnection decodes any percent escapes.
fn xmlSource(filename: &str) -> bool {
    let file = filename.split('#').next().unwrap_or_default();
    file.as_bytes().last_chunk::<4>().is_some_and(|s| s.eq_ignore_ascii_case(b".xml"))
}

fn xmlText(bytes: &[u8]) -> Option<std::borrow::Cow<'_, str>> {
    let big = bytes.starts_with(b"\xfe\xff") || bytes.starts_with(b"\0<\0?");
    if big || bytes.starts_with(b"\xff\xfe") || bytes.starts_with(b"<\0?\0") {
        let words = bytes.chunks_exact(2);
        if !words.remainder().is_empty() {
            return None;
        }
        let units = words.map(|pair| {
            if big { u16::from_be_bytes([pair[0], pair[1]]) }
            else { u16::from_le_bytes([pair[0], pair[1]]) }
        });
        return char::decode_utf16(units).collect::<Result<String, _>>().ok().map(Into::into);
    }
    let bytes = bytes.strip_prefix(b"\xef\xbb\xbf").unwrap_or(bytes);
    if bytes.starts_with(b"<?xml") {
        let end = bytes.iter().position(|c| *c == b'>')?;
        let decl = std::str::from_utf8(&bytes[..end]).ok()?.to_ascii_lowercase();
        if decl.contains("iso-8859-1") {
            return Some(bytes.iter().copied().map(char::from).collect::<String>().into());
        }
    }
    std::str::from_utf8(bytes).ok().map(Into::into)
}

/// Mirror OWNER's XMLLoader.XmlToPropsHandler for Java property files
/// and nested XML. Never open an external schema or expand custom DTDs.
/// A source rejected by the parser leaves the lower-priority settings intact.
fn loadXml(props: &mut Properties, data: &[u8]) {
    fn endElement(props: &mut Properties, key: &str, node: roxmltree::Node<'_, '_>) {
        let value: String = node.children().filter(|n| n.is_text()).filter_map(|n| n.text()).collect();
        let value = value.trim_matches(|c| c <= ' ');
        if !value.is_empty() {
            props.setProperty(JStr::from(key), JStr::from(value));
        }
    }
    let Some(text) = xmlText(data) else { return };
    let text = text.trim_start_matches('\u{feff}');
    const DTD: &str = "http://java.sun.com/dtd/properties.dtd";
    let java = text.split_once("<!DOCTYPE").is_some_and(|(_, decl)| {
        let mut words = decl.split('>').next().unwrap_or_default().split_ascii_whitespace();
        words.next() == Some("properties") && words.next() == Some("SYSTEM")
            && words.next().is_some_and(|uri| uri.trim_matches(['"', '\'']) == DTD)
            && words.next().is_none()
    });
    let options = roxmltree::ParsingOptions {
        allow_dtd: java && !text.contains("<!ENTITY"),
        entity_resolver: None,
        ..Default::default()
    };
    let Ok(document) = roxmltree::Document::parse_with_options(text, options) else { return };
    let root = document.root_element();
    if java {
        let mut values = Vec::new();
        if !root.has_tag_name("properties") || root.attribute("version").is_some_and(|v| v != "1.0") {
            return;
        }
        let mut comment_allowed = true;
        for node in root.children() {
            if node.is_text() && !node.text().unwrap_or_default().trim().is_empty() { return }
            if !node.is_element() { continue }
            if node.children().any(|child| child.is_element()) { return }
            if comment_allowed && node.has_tag_name("comment") {
                comment_allowed = false;
                continue;
            }
            comment_allowed = false;
            let Some(key) = node.attribute("key") else { return };
            if !node.has_tag_name("entry") || node.attributes().len() != 1 { return }
            if key != "comment" {
                values.push((key, node));
            }
        }
        for (key, node) in values {
            endElement(props, key, node);
        }
    } else {
        // SAX uses qualified element/attribute names. Insert attributes on
        // entry and direct text on exit so later duplicates win.
        let mut path = String::new();
        let mut stack: Vec<(roxmltree::Node<'_, '_>, usize)> = Vec::new();
        for node in root.descendants().filter(|n| n.is_element()) {
            while stack.last().is_some_and(|(prev, _)| prev.range().end <= node.range().start) {
                let (previous, size) = stack.pop().unwrap();
                endElement(props, &path, previous);
                path.truncate(size);
            }
            stack.push((node, path.len()));
            if !path.is_empty() { path.push('.') }
            let start = node.range().start + 1;
            let name = text[start..].split(|c: char| c.is_ascii_whitespace() || matches!(c, '/' | '>'))
                .next().unwrap_or_default();
            path.push_str(name);
            for attr in node.attributes() {
                let key = format!("{}.{}", path, &text[attr.range_qname()]);
                props.setProperty(JStr::from(key.as_str()), JStr::from(attr.value()));
            }
        }
        while let Some((node, size)) = stack.pop() {
            endElement(props, &path, node);
            path.truncate(size);
        }
    }
}

fn loadFile(props: &mut Properties, path: &Path, xml: bool) -> HtsResult<()> {
    match File::open(path) {
        Ok(mut file) => {
            if xml {
                use std::io::Read;
                let mut bytes = Vec::new();
                if file.read_to_end(&mut bytes).is_ok() {
                    loadXml(props, &bytes);
                }
                return Ok(());
            }
            if file.metadata().is_ok_and(|m| m.is_dir()) {
                // FileURLConnection exposes a directory as newline-separated names.
                let mut names = std::fs::read_dir(path).map_err(|e| Failure(3, e.to_string()))?
                    .map(|e| e.map(|v| v.file_name().to_string_lossy().into_owned()))
                    .collect::<Result<Vec<_>, _>>().map_err(|e| Failure(3, e.to_string()))?;
                names.sort();
                return load(props, names.join("\n").as_bytes());
            }
            load(props, file)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(Failure(3, format!("java.io.IOException: {e}"))),
    }
}

fn conversionFailure(field: &Field, value: &str, kind: &str, cause: &str) -> Failure {
    let error = if field.system {
        format!("org.broadinstitute.hellbender.exceptions.GATKException: Could not invoke the config getter: GATKConfig.{}", field.key.replace('.', "_"))
    } else {
        "java.lang.RuntimeException: java.lang.reflect.InvocationTargetException".to_owned()
    };
    Failure(3, format!("{error}\nCaused by: java.lang.reflect.InvocationTargetException\nCaused by: java.lang.UnsupportedOperationException: Cannot convert '{value}' to {kind}\nCaused by: {cause}"))
}

// Local property-to-property substitutions, in OWNER StrSubstitutor order.
// Environment and JVM properties are outside this local configuration.
fn replace(props: &Properties, mut src: &str, visiting: &mut Vec<String>) -> HtsResult<String> {
    let mut out = String::new();
    while let Some((prefix, rest)) = src.split_once("${") {
        let Some((name, suffix)) = rest.split_once('}') else { break };
        if name.is_empty() || name.contains(['\r', '\n']) || visiting.len() >= 64
            || visiting.iter().any(|key| key == name) {
            return Err(unsupported("recursive or invalid configuration substitution"));
        }
        let raw = props.getProperty(&JStr::from(name))
            .ok_or_else(|| unsupported("non-local configuration substitution"))?
            .to_rust_string().map_err(|_| unsupported("configuration substitution"))?;
        visiting.push(name.to_owned());
        let value = replace(props, &raw, visiting)?;
        visiting.pop();
        if value.contains('$') || out.len() + value.len() > 1 << 20 {
            return Err(unsupported("configuration substitution"));
        }
        out.push_str(prefix);
        out.push_str(&value);
        src = suffix;
    }
    out.push_str(src);
    Ok(out)
}

fn convert(field: &Field, props: &Properties, reads_only: bool) -> HtsResult<String> {
    let fallback;
    let text = match props.getProperty(&JStr::from(field.key)) {
        Some(text) => text,
        None => {
            fallback = JStr::from(field.default);
            &fallback
        }
    };
    // Decode strictly before substitution. Keep the UTF-16 representation for
    // Java-compatible parsers and reuse the decoded or expanded string below.
    let raw = text.to_rust_string().map_err(|_| unsupported(field.key))?;
    let expanded;
    let (text, value) = if raw.contains("${") {
        let value = replace(props, &raw, &mut Vec::new())?;
        expanded = JStr::from(value.as_str());
        (&expanded, value)
    } else {
        (text, raw)
    };
    match field.kind {
        FieldKind::String => Ok(value),
        FieldKind::Integer => parseInt(text).map(|v| v.to_string()).map_err(|_| {
            conversionFailure(field, &value, "int", &format!("java.lang.NumberFormatException: For input string: \"{value}\""))
        }),
        FieldKind::CustomBoolean => Ok(CustomBooleanConverter::convert(text).to_string()),
        FieldKind::Boolean => {
            for choice in ["true", "false"] {
                if text.equalsIgnoreCase(Some(&JStr::from(choice))) == Some(true) {
                    return Ok(choice.to_owned());
                }
            }
            Err(conversionFailure(field, &value, "boolean", &format!("java.lang.IllegalArgumentException: {value}")))
        }
        FieldKind::List => {
            let names = value.split(',').map(|s| s.trim_matches(|c| c <= ' ')).collect::<Vec<_>>();
            let local_filters = field.key == "read_filter_packages" && names.iter().all(|name|
                *name == field.default || name.strip_prefix(field.default).is_some_and(|s| s.starts_with('.')));
            // These readers resolve filter names from the configured packages
            // and never instantiate a variant annotation plugin.
            let read_list = reads_only && matches!(field.key, "read_filter_packages" | "annotation_packages");
            if !read_list && !local_filters && names.iter().copied().ne(field.default.split(',')) {
                return Err(unsupported(field.key));
            }
            Ok(names.join(", "))
        }
    }
}

fn injectSystemPropertiesFromConfig(config: &GATKConfig) -> HtsResult<()> {
    for field in SystemProperty::annotated() {
        match field.key {
            // ConfigFactory injects this validated key verbatim. Main checks
            // a distinct, uppercase process setting when decorating an error.
            // Retain the lowercase property in this command's configuration.
            "gatk_stacktrace_on_user_exception" => {}
            "samjdk.compression_level" | "samjdk.use_async_io_write_samtools" | "samjdk.use_async_io_read_samtools" => {}
            _ if config.get(field.key) == field.default => {}
            _ => return Err(unsupported(field.key)),
        }
    }
    Ok(())
}

pub(crate) fn initializeConfigurationsFromCommandLineArgs(args: &[impl AsRef<OsStr>]) -> HtsResult<Scope> {
    initialize(args, false)
}

pub(crate) fn initializeReadConfigurations(args: &[impl AsRef<OsStr>]) -> HtsResult<Scope> {
    initialize(args, true)
}

fn initialize(args: &[impl AsRef<OsStr>], reads_only: bool) -> HtsResult<Scope> {
    let filename = getConfigFilenameFromArgs(args)?;
    let local = Path::new("GATKConfig.properties");
    let config = if filename.is_some() || local.exists() {
        let mut props = Properties::new();
        load(&mut props, DEFAULT_RESOURCE.getResourceContentsAsStream()?)?;
        loadFile(&mut props, local, false)?;
        if let Some(path) = filename {
            loadFile(&mut props, &newURI(path)?, xmlSource(path))?;
        }
        // Accept old configuration files with empty placeholders. Never
        // treat runtime options as supported fields or silently discard them.
        for key in ["spark.driver.extraJavaOptions", "spark.executor.extraJavaOptions"] {
            if let Some(value) = props.getProperty(&JStr::from(key)) {
                let raw = value.to_rust_string().map_err(|_| unsupported(key))?;
                if !raw.is_empty() && !replace(&props, &raw, &mut Vec::new())?.is_empty() {
                    return Err(unsupported(key));
                }
            }
        }
        let mut values = BTreeMap::new();
        // OWNER resolves the system properties before the tool is constructed.
        for field in SystemProperty::annotated().chain(FIELDS.iter().filter(|f| !f.system)) {
            values.insert(field.key, convert(field, &props, reads_only)?);
        }
        let config = GATKConfig { values };
        injectSystemPropertiesFromConfig(&config)?;
        Some(Rc::new(config))
    } else {
        None
    };
    Ok(Scope(CURRENT.with(|slot| slot.replace(config))))
}

/// Compare effective values after property precedence, substitution and type
/// conversion. No configuration scope means the release defaults are in use.
pub(crate) fn firstNonDefaultSetting() -> Option<&'static str> {
    let config = getGATKConfig()?;
    for field in FIELDS {
        let value = config.get(field.key);
        let matches = match field.kind {
            // convert() joins normalized package names with ", " while
            // the annotation defaults use ",". Package order is significant.
            FieldKind::List => value.split(", ").eq(field.default.split(',')),
            _ => value == field.default,
        };
        if !matches {
            return Some(field.key);
        }
    }
    None
}

pub(crate) fn argumentDefault<'a>(config: &'a GATKConfig, key: &str) -> Option<&'a str> {
    Some(config.get(match key {
        "create-output-bam-index" => "createOutputBamIndex",
        "output-cram-version" => "outputCramVersion",
        "cloud-prefetch-buffer" => "cloudPrefetchBuffer",
        "cloud-index-prefetch-buffer" => "cloudIndexPrefetchBuffer",
        "gcs-max-retries" => "gcsMaxRetries",
        "gcs-project-for-requester-pays" => "gcsProjectForRequesterPays",
        _ => return None,
    }))
}

pub(crate) fn restrictedReadFilters() -> Option<Vec<&'static str>> {
    let config = getGATKConfig()?;
    if config.read_filter_packages() == "org.broadinstitute.hellbender.engine.filters" {
        return None;
    }
    Some(config.discoveredReadFilters())
}
