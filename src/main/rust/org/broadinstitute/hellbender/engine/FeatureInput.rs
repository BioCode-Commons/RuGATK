//! A feature's raw path, logical name and command-line representation are distinct.
#![allow(non_snake_case)]

pub const FEATURE_ARGUMENT_TAG_DELIMITER: &str = ":";

#[cfg(feature = "htsjdk-jni")]
pub use self::bridge::FeatureInput;
#[cfg(not(feature = "htsjdk-jni"))]
pub use self::native::FeatureInput;

/// Independent of the JVM, including when both backends are built.
pub mod native {
    use super::FEATURE_ARGUMENT_TAG_DELIMITER;
    use crate::failure::{Failure, HtsResult};
    use ruhtsjdk::htsjdk::io::{HtsPath, HtsPathError, IOPath};
    use rupicard_jdk::java::{io::file, lang::j_str::JStr, util::hash_map::StringValueMap};
    use std::{
        any::TypeId,
        borrow::Cow,
        hash::{Hash, Hasher},
        path::Path,
    };

    #[derive(Debug)]
    pub struct FeatureInput<'a> {
        path: HtsPath,
        tag: Option<&'a str>,
        // null and an empty map have different GATKPath equality and hashes.
        attributes: Option<Vec<(&'a str, &'a str)>>,
        featureCodecClass: Option<TypeId>,
    }

    impl<'a> FeatureInput<'a> {
        /// FeatureInput(String) runs the HtsPath constructor before tag binding.
        pub fn new(rawArgumentValue: &str) -> HtsResult<Self> {
            Self::newNullable(Some(rawArgumentValue))
        }

        pub fn newNullable(rawArgumentValue: Option<&str>) -> HtsResult<Self> {
            let path = match rawArgumentValue {
                Some(raw) => HtsPath::withHttpPathProvider(raw),
                None => HtsPath::fromNullable(None),
            }
            .map_err(pathFailure)?;
            Ok(Self {
                path,
                tag: None,
                attributes: None,
                featureCodecClass: None,
            })
        }

        /// Consume a tag already validated by Barclay. Borrow the original
        /// components so reading a name never builds a second map of Strings.
        pub fn from_argument(raw: &str, tag: Option<&'a str>) -> HtsResult<Self> {
            let mut input = Self::new(raw)?;
            let mut attributes = Vec::new();
            if let Some(tag) = tag {
                let mut fields = tag.split(',');
                input.tag = fields.next();
                for pair in fields {
                    let entry = pair.split_once('=').ok_or_else(|| {
                        Failure(3, "Expected a validated Barclay feature tag".into())
                    })?;
                    attributes.push(entry);
                }
            }
            // TaggedArgumentParser.populateArgumentTags sets an empty map
            // even if the option has no tag.
            input.setTagAttributes(Some(attributes));
            Ok(input)
        }

        #[cfg(feature = "native-import-cli")]
        pub fn fromSourcePath(source: crate::joint_arguments::SourcePath<'a>) -> HtsResult<Self> {
            Self::from_argument(source.raw, source.tag)
        }

        /// Command-line renderers that already have Barclay's parsed tag can
        /// forward its components directly, without splitting the tag again.
        #[cfg(feature = "native-import-cli")]
        pub fn fromParsedArgument(
            raw: &str,
            tag: Option<&'a rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument>,
        ) -> HtsResult<Self> {
            let Some(tag) = tag else {
                return Self::from_argument(raw, None);
            };
            let attributes = tag
                .attributes
                .iter()
                .map(|(key, value)| (key.as_str(), value.as_str()))
                .collect();
            Self::withAttributes(raw, tag.name.as_str(), attributes)
        }

        pub fn named(featurePath: &str, name: &'a str) -> HtsResult<Self> {
            Self::withAttributes(featurePath, name, Vec::new())
        }

        /// The supplied entries represent a map, with one entry per key.
        pub fn withAttributes(
            rawInputSpecifier: &str,
            name: &'a str,
            keyValueMap: Vec<(&'a str, &'a str)>,
        ) -> HtsResult<Self> {
            Self::withAttributesNullable(Some(rawInputSpecifier), Some(name), Some(keyValueMap))
        }

        pub fn withAttributesNullable(
            rawInputSpecifier: Option<&str>,
            name: Option<&'a str>,
            keyValueMap: Option<Vec<(&'a str, &'a str)>>,
        ) -> HtsResult<Self> {
            let mut input = Self::newNullable(rawInputSpecifier)?;
            let name = name.ok_or_else(|| illegalArgument("name"))?;
            // The misspelling is part of FeatureInput's Java exception text.
            let keyValueMap = keyValueMap.ok_or_else(|| illegalArgument("kevValueMap"))?;
            input.setTag(Some(name));
            input.setTagAttributes(Some(keyValueMap));
            Ok(input)
        }

        /// GATKPath(GATKPath) copies the URI and tags, with a fresh HashMap
        /// for any attributes. The transient feature codec is not inherited.
        pub fn fromGATKPath(
            path: &HtsPath,
            tag: Option<&'a str>,
            attributes: Option<&[(&'a str, &'a str)]>,
        ) -> Self {
            let attributes = attributes.map(|entries| {
                let map = StringValueMap::fromStringEntries(
                    entries.iter().map(|&pair| (JStr::from(pair.0), pair)),
                );
                map.values().copied().collect()
            });
            Self {
                path: HtsPath::copyOf(path),
                tag,
                attributes,
                featureCodecClass: None,
            }
        }

        pub fn withName(&self, name: &'a str, mut warn: impl FnMut(&str)) -> Self {
            let mut copy = Self::fromGATKPath(&self.path, self.tag, self.getTagAttributes());
            if let Some(old) = self.tag {
                warn(&format!(
                    "FeatureInput: user-provided tag name {old} will be replaced with {name}"
                ));
            }
            copy.setTag(Some(name));
            copy
        }

        pub fn setFeatureCodecClass(&mut self, featureCodecClass: Option<TypeId>) {
            self.featureCodecClass = featureCodecClass;
        }

        pub fn getFeatureCodecClass(&self) -> Option<TypeId> {
            self.featureCodecClass
        }

        pub fn getTag(&self) -> Option<&'a str> {
            self.tag
        }

        pub fn setTag(&mut self, name: Option<&'a str>) {
            self.tag = name;
        }

        pub fn getTagAttributes(&self) -> Option<&[(&'a str, &'a str)]> {
            self.attributes.as_deref()
        }

        pub fn setTagAttributes(&mut self, attributes: Option<Vec<(&'a str, &'a str)>>) {
            // Direct Rust callers supply entries in map order. Replacing a
            // value keeps the key's first position, as in a LinkedHashMap.
            self.attributes = attributes.map(|mut entries| {
                let mut count = 0;
                for i in 0..entries.len() {
                    let (key, value) = entries[i];
                    if let Some(previous) = entries[..count].iter_mut().find(|p| p.0 == key) {
                        previous.1 = value;
                    } else {
                        entries[count] = (key, value);
                        count += 1;
                    }
                }
                entries.truncate(count);
                entries
            });
        }

        pub fn getAttribute(&self, key: &str) -> HtsResult<Option<&'a str>> {
            self.getAttributeNullable(Some(key))
        }

        pub fn getAttributeNullable(&self, key: Option<&str>) -> HtsResult<Option<&'a str>> {
            let key = key.ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
            let attributes = self.getTagAttributes().ok_or_else(|| Failure(
                3, "java.lang.NullPointerException: Cannot invoke \"java.util.Map.get(Object)\" because the return value of \"org.broadinstitute.hellbender.engine.FeatureInput.getTagAttributes()\" is null".into()
            ))?;
            Ok(attributes
                .iter()
                .find_map(|&(k, value)| (k == key).then_some(value)))
        }

        pub fn hasUserSuppliedName(&self) -> bool {
            self.getTag().is_some()
        }

        pub fn getRawInputString(&self) -> &str {
            self.path.getRawInputString()
        }

        pub fn getFeaturePath(&self) -> &str {
            self.getRawInputString()
        }

        pub fn asHtsPath(&self) -> &HtsPath {
            &self.path
        }

        /// An opaque file URI has a null URI.getPath(). Preserve that case
        /// separately from an empty path or the literal string "null".
        fn makeIntoAbsolutePath(&self) -> HtsResult<Option<Cow<'_, str>>> {
            let raw = self.getRawInputString();
            if let Some(workspace) = genomicsDBPath(raw) {
                if workspace.contains("://") {
                    return Ok(Some(Cow::Borrowed(raw)));
                }
                let absolute = file::absolute(Path::new(workspace)).map_err(ioFailure)?;
                return Ok(Some(Cow::Owned(format!("gendb://{absolute}"))));
            }
            let scheme = self.path.getScheme();
            if scheme == "file" {
                return Ok(self.path.getURIPath().map(Cow::Borrowed));
            }
            // URI schemes compare case-insensitively for NIO lookup. GATK's
            // earlier comparison to the literal "file" is case-sensitive.
            if scheme.eq_ignore_ascii_case("file") {
                let path = self.path.toPath().map_err(pathFailure)?;
                return file::path_uri(path)
                    .map(|uri| Some(Cow::Owned(uri)))
                    .map_err(ioFailure);
            }
            if scheme.eq_ignore_ascii_case("https") || scheme.eq_ignore_ascii_case("http") {
                let uri = self.path.toPath().map_err(pathFailure)?;
                return Ok(Some(uri.to_string_lossy()));
            }
            Err(Failure(
                69,
                format!("Unsupported native FeatureInput URI scheme: {scheme}"),
            ))
        }

        pub fn getName(&self) -> HtsResult<Option<Cow<'_, str>>> {
            match self.getTag() {
                Some(tag) => Ok(Some(Cow::Borrowed(tag))),
                None => self.makeIntoAbsolutePath(),
            }
        }

        pub fn toString(&self) -> HtsResult<Option<Cow<'_, str>>> {
            let path = self.makeIntoAbsolutePath()?;
            match self.getTag() {
                Some(tag) => {
                    let path = path.as_deref().unwrap_or("null");
                    Ok(Some(Cow::Owned(format!(
                        "{tag}{FEATURE_ARGUMENT_TAG_DELIMITER}{path}"
                    ))))
                }
                None => Ok(path),
            }
        }

        pub fn hashCode(&self) -> i32 {
            let mut result = self.path.hashCode();
            if let Some(tag) = self.tag {
                result = result.wrapping_mul(31).wrapping_add(stringHash(tag));
            }
            if let Some(attributes) = self.getTagAttributes() {
                let hash = attributes.iter().fold(0i32, |sum, &(key, value)| {
                    sum.wrapping_add(stringHash(key) ^ stringHash(value))
                });
                result = result.wrapping_mul(31).wrapping_add(hash);
            }
            result.wrapping_add(31i32.wrapping_mul(stringHash(self.getRawInputString())))
        }

        pub fn equals(&self, other: &Self) -> bool {
            self == other
        }
    }

    impl PartialEq for FeatureInput<'_> {
        fn eq(&self, other: &Self) -> bool {
            self.path.equals(&other.path)
                && self.tag == other.tag
                && self.getRawInputString() == other.getRawInputString()
                && match (self.getTagAttributes(), other.getTagAttributes()) {
                    (None, None) => true,
                    (Some(a), Some(b)) => {
                        a.len() == b.len() && a.iter().all(|pair| b.contains(pair))
                    }
                    _ => false,
                }
        }
    }

    impl Eq for FeatureInput<'_> {}

    impl Hash for FeatureInput<'_> {
        fn hash<H: Hasher>(&self, state: &mut H) {
            state.write_i32(self.hashCode());
        }
    }

    // java.lang.String.hashCode on UTF-16 units, without allocating a JStr.
    fn stringHash(text: &str) -> i32 {
        text.encode_utf16().fold(0i32, |hash, unit| {
            hash.wrapping_mul(31).wrapping_add(i32::from(unit))
        })
    }

    // IOUtils.getGenomicsDBPath uses a greedy group before the final "://".
    fn genomicsDBPath(raw: &str) -> Option<&str> {
        let rest = raw.strip_prefix("gendb")?;
        let (scheme, workspace) = rest.rsplit_once("://")?;
        if scheme.is_empty() {
            Some(workspace)
        } else if scheme.len() > 1 {
            rest.strip_prefix('.')
        } else {
            None
        }
    }

    fn illegalArgument(message: &str) -> Failure {
        Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
    }

    fn pathFailure(error: HtsPathError) -> Failure {
        Failure(3, format!("{}: {error}", error.className()))
    }

    fn ioFailure(error: std::io::Error) -> Failure {
        Failure(3, format!("java.io.IOException: {error}"))
    }
}

// Existing callers use borrowed codec references and JVM filesystem providers.
#[cfg(feature = "htsjdk-jni")]
mod bridge {
    use crate::reference_types::{text, HtsResult};
    use jni::{objects::GlobalRef, JNIEnv};
    use std::sync::OnceLock;

    #[derive(Clone, Copy)]
    pub struct FeatureInput<'a> {
        raw: &'a str,
        tag: Option<&'a str>,
        codec: Option<&'a OnceLock<GlobalRef>>,
    }

    impl<'a> FeatureInput<'a> {
        /// Barclay has validated the tag and its attributes during argument parsing.
        /// Only the name is part of FeatureInput.toString(), never the attributes.
        pub fn from_argument(raw: &'a str, tag: Option<&'a str>) -> Self {
            Self {
                raw,
                tag: tag.map(|t| t.split_once(',').map_or(t, |(name, _)| name)),
                codec: None,
            }
        }

        pub(crate) fn named(raw: &'a str, name: &'a str) -> Self {
            Self {
                raw,
                tag: Some(name),
                codec: None,
            }
        }

        /// The parser owns the cache for the duration of one invocation. The
        /// feature manager and any additional reader instantiate separate codecs.
        pub(crate) fn withCodecCache(mut self, cache: &'a OnceLock<GlobalRef>) -> Self {
            self.codec = Some(cache);
            self
        }
        pub(crate) fn getFeatureCodecClass(self) -> Option<&'a GlobalRef> {
            self.codec.and_then(OnceLock::get)
        }
        pub(crate) fn setFeatureCodecClass(
            self,
            env: &mut JNIEnv,
            codec: &jni::objects::JObject,
        ) -> HtsResult<()> {
            if let Some(cache) = self.codec {
                let class = env.get_object_class(codec)?;
                let _ = cache.set(env.new_global_ref(class)?);
            }
            Ok(())
        }

        /// FeatureInput(GATKPath, String) replaces any user-supplied tag.
        pub(crate) fn withName(self, env: &mut JNIEnv, name: &'a str) -> HtsResult<Self> {
            if let Some(old) = self.tag {
                crate::logging_utils::log(
                    env,
                    "org.broadinstitute.hellbender.engine.FeatureInput",
                    "warn",
                    &format!(
                        "FeatureInput: user-provided tag name {old} will be replaced with {name}"
                    ),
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
            let uri = env
                .call_method(&path, "getURI", "()Ljava/net/URI;", &[])?
                .l()?;
            let scheme = env
                .call_method(&uri, "getScheme", "()Ljava/lang/String;", &[])?
                .l()?;
            if scheme.is_null() || text(env, &scheme, "toString")? == "file" {
                return text(env, &uri, "getPath");
            }
            let nio = crate::gatk_path::toPath(env, &path)?;
            let absolute = env
                .call_method(nio, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
                .l()?;
            let uri = env
                .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
                .l()?;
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
}
