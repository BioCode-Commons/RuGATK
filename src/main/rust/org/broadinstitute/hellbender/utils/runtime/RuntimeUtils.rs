//! Release metadata for the GATK 4.7.0.0 command-line runtime.
#![allow(non_snake_case)]
use crate::reference_types::{exception_if, text, HtsResult};
use jni::{objects::JObject, JNIEnv};

// Native tools have no Java Class. The checksum-locked header archive retains
// this original Barclay class and the original GATK package metadata together.
const RELEASE_CLASS: &str = "org/broadinstitute/barclay/utils/Utils";

fn package<'j>(env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
    let class = env.find_class(RELEASE_CLASS)?;
    Ok(env
        .call_method(class, "getPackage", "()Ljava/lang/Package;", &[])?
        .l()?)
}

pub(crate) fn getToolkitName(env: &mut JNIEnv) -> HtsResult<String> {
    let package = package(env)?;
    let title = env
        .call_method(
            &package,
            "getImplementationTitle",
            "()Ljava/lang/String;",
            &[],
        )?
        .l()?;
    if title.is_null() {
        text(env, &package, "getName")
    } else {
        text(env, &title, "toString")
    }
}

pub(crate) fn getVersion(env: &mut JNIEnv) -> HtsResult<String> {
    let package = package(env)?;
    let version = env
        .call_method(
            package,
            "getImplementationVersion",
            "()Ljava/lang/String;",
            &[],
        )?
        .l()?;
    if version.is_null() {
        Ok("Unavailable".into())
    } else {
        text(env, &version, "toString")
    }
}

/// Resolve the class's own jar instead of the first manifest on the classpath.
/// JarURLConnection handles escaped URLs and the JDK parses continuation lines.
pub(crate) fn getManifest<'j>(env: &mut JNIEnv<'j>) -> HtsResult<Option<JObject<'j>>> {
    let class = env.find_class(RELEASE_CLASS)?;
    let resource = env.new_string("Utils.class")?;
    let url = env
        .call_method(
            class,
            "getResource",
            "(Ljava/lang/String;)Ljava/net/URL;",
            &[(&resource).into()],
        )?
        .l()?;
    if url.is_null() || text(env, &url, "getProtocol")? != "jar" {
        return Ok(None);
    }
    let read = |env: &mut JNIEnv<'j>| -> HtsResult<Option<JObject<'j>>> {
        let connection = env
            .call_method(url, "openConnection", "()Ljava/net/URLConnection;", &[])?
            .l()?;
        let manifest = env
            .call_method(connection, "getManifest", "()Ljava/util/jar/Manifest;", &[])?
            .l()?;
        if manifest.is_null() {
            return Ok(None);
        }
        Ok(Some(
            env.call_method(
                manifest,
                "getMainAttributes",
                "()Ljava/util/jar/Attributes;",
                &[],
            )?
            .l()?,
        ))
    };
    match read(env) {
        Err(_) if exception_if(env, "java/io/IOException")?.is_some() => Ok(None),
        result => result,
    }
}

pub(crate) fn attribute(env: &mut JNIEnv, attrs: &JObject, name: &str) -> HtsResult<String> {
    let key = env.new_string(name)?;
    let s = env
        .call_method(
            attrs,
            "getValue",
            "(Ljava/lang/String;)Ljava/lang/String;",
            &[(&key).into()],
        )?
        .l()?;
    if s.is_null() {
        Ok("unknown".into())
    } else {
        text(env, &s, "toString")
    }
}
