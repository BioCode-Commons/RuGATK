//! Local GATKPath. Keep the spelling provided by the user separate from
//! the URI and the filesystem path resolved by the RuHTSJDK provider.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::scalarGATKPath,
};
use ruhtsjdk::htsjdk::io::{HtsPath, HtsPathError, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_map::StringValueMap};
use std::{
    fmt,
    hash::{Hash, Hasher},
    io::{Read, Write},
    path::Path,
};

pub const HDFS_SCHEME: &str = "hdfs";

#[derive(Debug)]
pub struct GATKPath<'a> {
    path: HtsPath,
    tagName: Option<&'a str>,
    tagAttributes: Option<Vec<(&'a str, &'a str)>>,
}

/// Barclay reports a failed path constructor before any provider access.
pub(crate) fn argumentFailure(name: &str, raw: &str) -> Failure {
    Failure(1, format!(
        "Argument {name} has a bad value: {raw}. Failure constructing 'GATKPath' from the string '{raw}'."
    ))
}

/// Barclay constructs each member before the next untagged null can clear
/// the collection. Tags were validated by the parser and do not affect URI
/// construction. Never resolve a discarded path or open its provider.
pub(crate) fn validateClearedPaths(
    args: &ParsedArguments<'_>,
    name: &str,
    requiredAlias: Option<&str>,
) -> HtsResult<()> {
    for (values, _) in args.clearedGroups(name) {
        for raw in values {
            HtsPath::new(raw).map_err(|_| argumentFailure(name, raw))?;
        }
        if let Some(alias) = requiredAlias {
            return Err(Failure(1, format!(r#"Non "null" value must be provided for '{alias}'"#)));
        }
    }
    Ok(())
}

fn pathFailure(error: HtsPathError) -> Failure {
    Failure(3, format!("{}: {error}", error.className()))
}

// Preserve the read engine's user error for inaccessible providers, but
// an invalid URI passed to Path.of is a runtime argument error.
pub(crate) fn inputPathFailure(error: HtsPathError) -> Failure {
    if error.className() == "java.lang.IllegalArgumentException" {
        pathFailure(error)
    } else {
        Failure(2, error.to_string())
    }
}

impl<'a> GATKPath<'a> {
    pub fn new(raw: &str) -> HtsResult<Self> {
        Self::newNullable(Some(raw))
    }

    pub fn newNullable(raw: Option<&str>) -> HtsResult<Self> {
        Ok(Self {
            path: HtsPath::fromNullable(raw).map_err(pathFailure)?,
            tagName: None,
            tagAttributes: None,
        })
    }

    /// The parser has validated the tag syntax and rejected duplicate keys.
    /// Barclay assigns an empty attribute map even to an untagged argument.
    pub fn fromArguments(args: &'a ParsedArguments<'_>, name: &str) -> HtsResult<Option<Self>> {
        let Some(raw) = scalarGATKPath(args, name) else { return Ok(None) };
        Self::fromArgument(name, raw, args.tags(name).first().and_then(Option::as_deref)).map(Some)
    }

    /// The collection parser has expanded list files and consumed untagged
    /// clears. A surviving "null" is a literal filename, including in a list.
    pub(crate) fn fromCollectionArguments(
        args: &'a ParsedArguments<'_>,
        name: &str,
        required_alias: Option<&str>,
    ) -> HtsResult<Vec<Self>> {
        validateClearedPaths(args, name, required_alias)?;
        let tags = args.tags(name);
        args.values(name).iter().enumerate()
            .map(|(i, raw)| Self::fromArgument(name, raw, tags.get(i).and_then(Option::as_deref)))
            .collect()
    }

    fn fromArgument(name: &str, raw: &str, tag: Option<&'a str>) -> HtsResult<Self> {
        let mut path = Self::new(raw).map_err(|_| argumentFailure(name, raw))?;
        let mut attributes = Vec::new();
        if let Some(tag) = tag {
            let mut parts = tag.split(',');
            path.tagName = parts.next();
            for pair in parts {
                attributes.push(pair.split_once('=').ok_or("Expected a validated Barclay path tag")?);
            }
        }
        path.tagAttributes = Some(attributes);
        Ok(path)
    }

    pub fn copyOf(source: &Self) -> Self {
        // The copy constructor takes a fresh HashMap, so iteration can
        // differ from the original LinkedHashMap's insertion order.
        let tagAttributes = source.getTagAttributes().map(|entries| {
            let copy = StringValueMap::fromStringEntries(
                entries.iter().map(|&entry| (JStr::from(entry.0), entry)),
            );
            copy.values().copied().collect()
        });
        Self {
            path: HtsPath::copyOf(&source.path),
            tagName: source.tagName,
            tagAttributes,
        }
    }

    pub fn asHtsPath(&self) -> &HtsPath {
        &self.path
    }

    pub fn getRawInputString(&self) -> &str {
        self.path.getRawInputString()
    }

    pub fn getURIString(&self) -> &str {
        self.path.getURIString()
    }

    pub fn toPath(&self) -> HtsResult<&Path> {
        // An invalid file: URI fails before an open is attempted. Preserve
        // the provider's exception class separately from write I/O errors.
        self.path.toPath().map_err(pathFailure)
    }

    pub fn getInputStream(&self) -> HtsResult<Box<dyn Read + Send>> {
        if !self.path.isPath() {
            return Err(Failure(2, self.path.getToPathFailureReason()));
        }
        self.path.getInputStream().map_err(pathFailure)
    }

    pub fn getOutputStream(&self) -> HtsResult<Box<dyn Write + Send>> {
        if !self.path.isPath() {
            return Err(Failure(2, self.path.getToPathFailureReason()));
        }
        self.path.getOutputStream().map_err(pathFailure)
    }

    pub fn isHadoopURL(&self) -> bool {
        self.path.getScheme() == HDFS_SCHEME
    }

    pub fn setTag(&mut self, name: Option<&'a str>) {
        self.tagName = name;
    }

    pub fn getTag(&self) -> Option<&'a str> {
        self.tagName
    }

    pub fn setTagAttributes(&mut self, entries: Option<Vec<(&'a str, &'a str)>>) {
        self.tagAttributes = entries.map(|mut entries| {
            // Map replacement retains the first insertion position.
            let mut count = 0;
            for index in 0..entries.len() {
                let (key, value) = entries[index];
                if let Some(pair) = entries[..count].iter_mut().find(|pair| pair.0 == key) {
                    pair.1 = value;
                } else {
                    entries[count] = (key, value);
                    count += 1;
                }
            }
            entries.truncate(count);
            entries
        });
    }

    pub fn getTagAttributes(&self) -> Option<&[(&'a str, &'a str)]> {
        self.tagAttributes.as_deref()
    }

    pub fn toString(&self) -> String {
        self.to_string()
    }

    pub fn tagNameAndAttributesAreEqual(first: &Self, second: &Self) -> bool {
        first.getTag() == second.getTag()
            && match (first.getTagAttributes(), second.getTagAttributes()) {
                (None, None) => true,
                (Some(a), Some(b)) => a.len() == b.len() && a.iter().all(|pair| b.contains(pair)),
                _ => false,
            }
    }

    pub fn equals(&self, other: &Self) -> bool {
        self.path.equals(&other.path) && Self::tagNameAndAttributesAreEqual(self, other)
    }

    pub fn hashCode(&self) -> i32 {
        let mut hash = self.path.hashCode();
        if let Some(tag) = self.getTag() {
            hash = hash.wrapping_mul(31).wrapping_add(JStr::from(tag).hashCode());
        }
        if let Some(attributes) = self.getTagAttributes() {
            let mapHash = attributes.iter().fold(0i32, |sum, &(key, value)| {
                sum.wrapping_add(JStr::from(key).hashCode() ^ JStr::from(value).hashCode())
            });
            hash = hash.wrapping_mul(31).wrapping_add(mapHash);
        }
        hash
    }
}

impl fmt::Display for GATKPath<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.getRawInputString())?;
        if let (Some(tag), Some(attributes)) = (self.getTag(), self.getTagAttributes()) {
            write!(f, ":{tag}")?;
            for (key, value) in attributes {
                write!(f, ",{key}={value}")?;
            }
        }
        Ok(())
    }
}

impl PartialEq for GATKPath<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.equals(other)
    }
}

impl Eq for GATKPath<'_> {}

impl Hash for GATKPath<'_> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_i32(self.hashCode());
    }
}
