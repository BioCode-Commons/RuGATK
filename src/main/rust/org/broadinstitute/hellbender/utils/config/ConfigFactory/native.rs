//! ConfigFactory.java. Local properties used by SAMWriterReadWalker.
//! A command scope owns the settings until its readers and writers close.
#![allow(non_snake_case)]
use crate::{
    custom_boolean_converter::CustomBooleanConverter,
    failure::{Failure, HtsResult},
    gatk_config::{Field, FieldKind, GATKConfig, FIELDS},
    system_property::SystemProperty,
};
use rupicard_jdk::java::{
    lang::{integer::parseInt, j_str::JStr},
    util::properties::{LoadError, Properties},
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use std::{cell::RefCell, collections::BTreeMap, ffi::OsStr, fs::File, path::{Path, PathBuf}, rc::Rc};

const DEFAULT_RESOURCE: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/utils/config/GATKConfig.properties"
));
pub(crate) const GATK_CONFIG_FILE_OPTION: &str = "gatk-config-file";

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

fn loadFile(props: &mut Properties, path: &Path) -> HtsResult<()> {
    if path.extension().is_some_and(|s| s.eq_ignore_ascii_case("xml")) {
        return Err(unsupported("XML"));
    }
    match File::open(path) {
        Ok(file) => {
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

fn convert(field: &Field, text: &JStr) -> HtsResult<String> {
    let value = text.to_rust_string().map_err(|_| unsupported(field.key))?;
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
            if !local_filters && names.iter().copied().ne(field.default.split(',')) {
                return Err(unsupported(field.key));
            }
            Ok(names.join(", "))
        }
    }
}

fn injectSystemPropertiesFromConfig(config: &GATKConfig) -> HtsResult<()> {
    for field in SystemProperty::annotated() {
        match field.key {
            "samjdk.compression_level" | "samjdk.use_async_io_write_samtools" | "samjdk.use_async_io_read_samtools" => {}
            _ if config.get(field.key) == field.default => {}
            _ => return Err(unsupported(field.key)),
        }
    }
    Ok(())
}

pub(crate) fn initializeConfigurationsFromCommandLineArgs(args: &[impl AsRef<OsStr>]) -> HtsResult<Scope> {
    let filename = getConfigFilenameFromArgs(args)?;
    let local = Path::new("GATKConfig.properties");
    let config = if filename.is_some() || local.exists() {
        let mut props = Properties::new();
        load(&mut props, DEFAULT_RESOURCE)?;
        loadFile(&mut props, local)?;
        if let Some(path) = filename {
            loadFile(&mut props, &newURI(path)?)?;
        }
        let mut values = BTreeMap::new();
        // OWNER resolves the system properties before the tool is constructed.
        for field in SystemProperty::annotated().chain(FIELDS.iter().filter(|f| !f.system)) {
            let fallback = JStr::from(field.default);
            let text = props.getProperty(&JStr::from(field.key)).unwrap_or(&fallback);
            let raw = text.to_rust_string().map_err(|_| unsupported(field.key))?;
            let expanded;
            let text = if raw.contains("${") {
                expanded = JStr::from(replace(&props, &raw, &mut Vec::new())?.as_str());
                &expanded
            } else { text };
            values.insert(field.key, convert(field, text)?);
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
