//! upstream: src/main/java/org/broadinstitute/hellbender/utils/runtime/RuntimeUtils.java @ 0cde69e
//! status: partial
//! omitted: which, toolDisplayName (tool listing runs stock) and the process helpers (no
//!   ported caller yet)

use crate::java::lang::JStr::JStr;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::JResult;
use crate::rugatk::spi::runtime::{Query, RuntimeService, query};

/// A manifest's main attributes, as `java.util.jar.Attributes` holds them.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Manifest {
    pub attributes: Vec<(JStr, Option<JStr>)>,
}

impl Manifest {
    /// `getMainAttributes().getValue(name)`: attribute names compare ignoring ASCII case.
    pub fn getValue(&self, name: &str) -> Option<JStr> {
        self.attributes
            .iter()
            .find(|(k, _)| {
                k.as_units().len() == name.len()
                    && k.as_units()
                        .iter()
                        .zip(name.bytes())
                        .all(|(&a, b)| a < 0x80 && (a as u8).eq_ignore_ascii_case(&b))
            })
            .and_then(|(_, v)| v.clone())
    }
}

/// `getToolkitName(Class<?> clazz)`: the package's implementation title, else its name.
pub fn getToolkitName(s: &mut Session, clazz: &str) -> JResult<JStr> {
    let mut r = s.query(&[
        Query::with(query::PACKAGE_IMPLEMENTATION_TITLE, clazz),
        Query::with(query::PACKAGE_NAME, clazz),
    ])?;
    let name = r.remove(1);
    match r.remove(0)?.into_str()? {
        Some(title) => Ok(title),
        None => Ok(name?.into_str()?.unwrap_or_default()),
    }
}

/// `getVersion(Class<?> clazz)`: the package's implementation version, else "Unavailable".
pub fn getVersion(s: &mut Session, clazz: &str) -> JResult<JStr> {
    let v = s
        .query(&[Query::with(query::PACKAGE_IMPLEMENTATION_VERSION, clazz)])?
        .remove(0)?
        .into_str()?;
    Ok(v.unwrap_or_else(|| JStr::from("Unavailable")))
}

fn simple_name(clazz: &str) -> &str {
    clazz.rsplit('.').next().unwrap_or(clazz)
}

/// `getManifest(Class<?> clazz)`: the manifest of the jar the class was loaded from, or
/// `None` (not in a jar, or the manifest cannot be read).
pub fn getManifest(s: &mut Session, clazz: &str) -> JResult<Option<Manifest>> {
    let resource = format!("{}.class", simple_name(clazz));
    let url = s
        .query(&[Query::with2(query::CLASS_RESOURCE, clazz, &resource)])?
        .remove(0)?
        .into_str()?;
    let Some(url) = url else {
        return Ok(None);
    };
    if !url.startsWith(&JStr::from("jar")) {
        return Ok(None);
    }
    let units = url.as_units();
    // classPath.substring(0, classPath.lastIndexOf("!") + 1) + "/META-INF/MANIFEST.MF"
    let cut = units
        .iter()
        .rposition(|&c| c == u16::from(b'!'))
        .map_or(0, |i| i + 1);
    let mut manifest_path = JStr::from_slice(&units[..cut]);
    manifest_path.push_str("/META-INF/MANIFEST.MF");
    let attributes = match s
        .query(&[Query {
            kind: query::MANIFEST_MAIN_ATTRIBUTES,
            arg1: Some(manifest_path),
            arg2: None,
        }])?
        .remove(0)
    {
        // An IOException while reading means "no manifest".
        Err(e) if e.is_instance_of("java.io.IOException") => return Ok(None),
        other => other?.into_list()?,
    };
    let Some(list) = attributes else {
        return Ok(None);
    };
    let attributes = list
        .chunks(2)
        .map(|kv| (kv[0].clone().unwrap_or_default(), kv.get(1).cloned().flatten()))
        .collect();
    Ok(Some(Manifest { attributes }))
}
