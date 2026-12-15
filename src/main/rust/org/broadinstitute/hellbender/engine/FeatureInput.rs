//! FeatureInput keeps the raw path used by readers distinct from the logical
//! name and the absolute representation used in diagnostics and VCF headers.
#![allow(non_snake_case)]

use crate::reference_types::{text, HtsResult};
use jni::JNIEnv;

#[derive(Clone, Copy)]
pub struct FeatureInput<'a> {
    raw: &'a str,
    tag: Option<&'a str>,
}

impl<'a> FeatureInput<'a> {
    /// Barclay has validated the tag and its attributes during argument parsing.
    /// Only the name is part of FeatureInput.toString(), never the attributes.
    pub fn from_argument(raw: &'a str, tag: Option<&'a str>) -> Self {
        Self {
            raw,
            tag: tag.map(|t| t.split_once(',').map_or(t, |(name, _)| name)),
        }
    }

    pub(crate) fn named(raw: &'a str, name: &'a str) -> Self {
        Self { raw, tag: Some(name) }
    }

    /// FeatureInput(GATKPath, String) replaces any user-supplied tag.
    pub(crate) fn withName(self, env: &mut JNIEnv, name: &'a str) -> HtsResult<Self> {
        if let Some(old) = self.tag {
            crate::logging_utils::log(
                env,
                "org.broadinstitute.hellbender.engine.FeatureInput",
                "warn",
                &format!("FeatureInput: user-provided tag name {old} will be replaced with {name}"),
            )?;
        }
        Ok(Self::named(self.raw, name))
    }

    pub(crate) fn getTag(self) -> Option<&'a str> {
        self.tag
    }
    pub(crate) fn getFeaturePath(self) -> &'a str {
        self.raw
    }

    fn makeIntoAbsolutePath(self, env: &mut JNIEnv) -> HtsResult<String> {
        if let Some(ws) = crate::io_utils::getGenomicsDBPath(self.raw) {
            return crate::io_utils::getAbsolutePathWithGenomicsDBURIScheme(env, ws);
        }
        let path = env.new_object(
            "htsjdk/io/HtsPath",
            "(Ljava/lang/String;)V",
            &[(&env.new_string(self.raw)?).into()],
        )?;
        let uri = env.call_method(&path, "getURI", "()Ljava/net/URI;", &[])?.l()?;
        let scheme = env.call_method(&uri, "getScheme", "()Ljava/lang/String;", &[])?.l()?;
        if scheme.is_null() || text(env, &scheme, "toString")? == "file" {
            return text(env, &uri, "getPath");
        }
        let nio = crate::gatk_path::toPath(env, &path)?;
        let absolute = env.call_method(nio, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?.l()?;
        let uri = env.call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?.l()?;
        text(env, &uri, "toString")
    }

    pub(crate) fn getName(self, env: &mut JNIEnv) -> HtsResult<String> {
        match self.tag {
            Some(name) => Ok(name.to_owned()),
            None => self.makeIntoAbsolutePath(env),
        }
    }

    pub(crate) fn toString(self, env: &mut JNIEnv) -> HtsResult<String> {
        match self.tag {
            Some(name) => Ok(format!("{name}:{}", self.makeIntoAbsolutePath(env)?)),
            None => self.getName(env),
        }
    }
}
