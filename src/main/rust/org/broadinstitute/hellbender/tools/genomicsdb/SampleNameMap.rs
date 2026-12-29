//! Sample-to-file mappings for the native local-file importer.
//! Keep the original path spellings until the consumer requests a filesystem path.
#![allow(non_snake_case)]

use crate::{failure::HtsResult, gatk_path::GATKPath};
use std::{
    cmp::Ordering,
    collections::HashMap,
    fs, io,
    path::{Path, PathBuf},
};

#[derive(Default)]
pub struct SampleNameMap {
    sampleNameToVcfPath: HashMap<String, String>,
    sampleNameToVcfIndexPath: HashMap<String, String>,
}

fn invalid(reason: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, format!("Bad input: {reason}"))
}

fn trim(value: &str) -> &str {
    value.trim_matches(|c: char| c <= ' ')
}

fn sampleNameIsLegal(name: &str) -> bool {
    !name.is_empty() && trim(name) == name
}

fn illegalUriChar(c: char) -> bool {
    c.is_control() || c.is_whitespace()
        || matches!(c, '<' | '>' | '"' | '{' | '}' | '|' | '\\' | '^' | '\u{60}' | '#')
}

fn validEscape(raw: &str, pos: usize) -> bool {
    raw.as_bytes().get(pos + 1..pos + 3)
        .is_some_and(|p| p.iter().all(u8::is_ascii_hexdigit))
}

// The two path columns use new URI(String), even without index checks.
// Do not resolve a provider or unescape a scheme-less filename here.
fn validateMapUri(raw: &str) -> io::Result<()> {
    let error = |reason: &str, pos: usize| {
        let index = raw[..pos].encode_utf16().count();
        io::Error::new(io::ErrorKind::InvalidInput, format!(
            "Malformed URI: java.net.URISyntaxException: {reason} at index {index}: {raw}"
        ))
    };
    let mut start = 0;
    let mut part = "path";
    if let Some((scheme, rest)) = raw.split_once(':').filter(|(s, _)| !s.contains(['/', '?', '#'])) {
        if scheme.is_empty() {
            return Err(error("Expected scheme name", 0));
        }
        for (i, c) in scheme.char_indices() {
            if !(c.is_ascii_alphabetic() || i > 0 && (c.is_ascii_digit() || "+-.".contains(c))) {
                return Err(error("Illegal character in scheme name", i));
            }
        }
        start = scheme.len() + 1;
        if rest.is_empty() || rest.starts_with('#') {
            return Err(error("Expected scheme-specific part", start));
        }
        if !rest.starts_with('/') {
            part = "opaque part";
        }
    }
    if raw[start..].starts_with("//") {
        start += 2;
        if start == raw.len() {
            return Err(error("Expected authority", start));
        }
        part = "authority";
        let authority = raw[start..].split(['/', '?', '#']).next().unwrap_or_default();
        if authority.contains(['[', ']']) {
            validateServer(raw, authority, start, &error)?;
            start += authority.len();
            part = "path";
        }
    }
    for (offset, c) in raw[start..].char_indices() {
        let pos = start + offset;
        match c {
            '/' if part == "authority" => part = "path",
            '?' if part == "path" || part == "authority" => part = "query",
            '#' if part != "fragment" => part = "fragment",
            '%' if !validEscape(raw, pos) => {
                return Err(error("Malformed escape pair", pos));
            }
            _ if illegalUriChar(c) || part == "path" && matches!(c, '[' | ']') => {
                // The JDK reports a rejected authority at its beginning.
                let at = if part == "authority" { start } else { pos };
                return Err(error(&format!("Illegal character in {part}"), at));
            }
            _ => {}
        }
    }
    Ok(())
}

fn validateServer(
    raw: &str,
    authority: &str,
    start: usize,
    error: &impl Fn(&str, usize) -> io::Error,
) -> io::Result<()> {
    // A bracketed host makes this a server authority. Ordinary
    // registry-based authorities need not have a numeric port.
    if authority.chars().any(illegalUriChar) {
        return Err(error("Illegal character in authority", start));
    }
    let (user, host) = authority.split_once('@').unwrap_or(("", authority));
    let at = start + authority.len() - host.len();
    for (i, c) in user.char_indices() {
        if c == '%' && !validEscape(user, i) {
            return Err(error("Malformed escape pair", start + i));
        }
        if matches!(c, '[' | ']') {
            return Err(error("Illegal character in user info", start + i));
        }
    }
    let Some(literal) = host.strip_prefix('[') else {
        let pos = host.find(['[', ']', '@']).unwrap_or_default();
        let what = if host[..pos].contains(':') { "port number" } else { "hostname" };
        return Err(error(&format!("Illegal character in {what}"), at + pos));
    };
    let end = literal.find(']').unwrap_or(literal.len());
    if end == 0 || end == literal.len() {
        return Err(error("Expected closing bracket for IPv6 address", at + 1 + end));
    }
    let (ip, zone) = literal[..end].split_once('%')
        .map_or((&literal[..end], None), |(ip, zone)| (ip, Some(zone)));
    if ip.parse::<std::net::Ipv6Addr>().is_err() {
        let reason = if ip.split(':').all(|v| !v.is_empty() && v.len() <= 4
            && v.bytes().all(|c| c.is_ascii_hexdigit())) && ip.split(':').count() < 8 {
            "IPv6 address too short"
        } else {
            "Malformed IPv6 address"
        };
        return Err(error(reason, at + 1));
    }
    if let Some(zone) = zone {
        if zone.is_empty() {
            return Err(io::Error::new(io::ErrorKind::InvalidInput, format!(
                "Malformed URI: java.net.URISyntaxException: scope id expected: {raw}"
            )));
        }
        if let Some(i) = zone.find(|c: char| !c.is_ascii_alphanumeric() && c != '_' && c != '.') {
            return Err(error("Illegal character in scope id", at + 2 + ip.len() + i));
        }
    }
    let tail = &literal[end + 1..];
    if !tail.is_empty() {
        let Some(port) = tail.strip_prefix(':') else {
            return Err(error("Expected port number", at + end + 2));
        };
        if let Some(i) = port.find(|c: char| !c.is_ascii_digit()) {
            return Err(error("Illegal character in port number", at + end + 3 + i));
        }
        if !port.is_empty() && port.parse::<i32>().is_err() {
            return Err(error("Malformed port number", at + end + 3));
        }
    }
    Ok(())
}

// TreeMap compares UTF-16 code units. Sorting once at handoff keeps the
// importer's sample and batch order identical regardless of input row order.
fn compareNames(left: &str, right: &str) -> Ordering {
    left.encode_utf16().cmp(right.encode_utf16())
}

impl SampleNameMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// Preserve Files.readAllLines error precedence and CR, LF and CRLF behavior.
    /// The importer checks each path after insertion and before the next row.
    pub fn loadSampleNameMapFile(
        path: &Path,
        mut check: impl FnMut(&str, Option<&str>) -> io::Result<()>,
    ) -> io::Result<Self> {
        Self::loadWithSample(path, |_, file, index| check(file, index))
    }

    // Keep the original name for diagnostics until all raw paths and
    // duplicates have been validated. Decode file URIs only for local I/O.
    pub(crate) fn loadWithSample(
        path: &Path,
        mut check: impl FnMut(&str, &str, Option<&str>) -> io::Result<()>,
    ) -> io::Result<Self> {
        use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
        let text = fs::read_to_string(path).map_err(|cause| {
            let name = path.to_str().and_then(|s| HtsPath::new(s).ok())
                .map(|p| p.getURI().to_owned()).unwrap_or_else(|| path.display().to_string());
            io::Error::new(cause.kind(), format!(
                "Couldn't read file {name}. Error was: exception while reading sample->filename mapping file"
            ))
        })?;
        if text.is_empty() {
            return Err(invalid("At least 1 sample is required but none were found in the sample mapping file"));
        }
        let mut map = Self::new();
        let mut remaining = text.as_str();
        while !remaining.is_empty() {
            let line = match remaining.find(['\r', '\n']) {
                Some(end) => {
                    let (line, rest) = remaining.split_at(end);
                    remaining = rest.strip_prefix("\r\n").unwrap_or(&rest[1..]);
                    line
                }
                None => std::mem::take(&mut remaining),
            };
            // split retains trailing empty columns, like String.split("\\t", -1).
            let mut fields = line.split('\t');
            let sample = fields.next().unwrap_or_default();
            let file = fields.next();
            let index = fields.next().map(trim);
            if file.is_none() || fields.next().is_some() {
                return Err(invalid(format!(
                    "Sample name map file must have 2 or 3 fields per line in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\nbut found line: \"{line}\" with {} fields",
                    line.split('\t').count()
                )));
            }
            let file = trim(file.unwrap_or_default());
            if !sampleNameIsLegal(sample) || file.is_empty() {
                return Err(invalid(format!(
                    "Sample name map file must have lines in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\n but found line: '{line}'\nValid sample names must be non-empty strings that cannot begin or end with whitespace and valid file names must be non-empty and not all whitespace"
                )));
            }
            if index == Some("") {
                return Err(invalid(format!(
                    "Found a line in the sample name map file with an empty or all-whitespace value for the index:\n\"{line}\""
                )));
            }
            // A malformed file wins over a duplicate, but a duplicate wins
            // over a malformed (nonempty) index on that same line.
            validateMapUri(file)?;
            map.insert(sample, file, index, true)?;
            if let Some(raw) = index {
                validateMapUri(raw)?;
            }
            check(sample, file, index)?;
        }
        Ok(map)
    }

    pub fn addSample(&mut self, sample: &str, file: &str) -> io::Result<()> {
        self.addSampleWithIndex(sample, file, None)
    }

    pub fn addSampleWithIndex(
        &mut self,
        sample: &str,
        file: &str,
        index: Option<&str>,
    ) -> io::Result<()> {
        if !sampleNameIsLegal(sample) || file.is_empty() {
            return Err(invalid(format!(
                "Sample name {sample} is not legal. Sample names must be non-empty and not contain leading or trailing whitespace"
            )));
        }
        self.insert(sample, file, index, false)
    }

    fn insert(
        &mut self,
        sample: &str,
        file: &str,
        index: Option<&str>,
        from_map: bool,
    ) -> io::Result<()> {
        if let Some(previous) = self.sampleNameToVcfPath.insert(sample.into(), file.into()) {
            let message = if from_map {
                format!("Found two mappings for the same sample: {sample}\n{file}\n{previous}")
            } else {
                format!("Duplicate sample: {sample}. Sample was found in both {file} and {previous}.")
            };
            return Err(invalid(message));
        }
        // A second index for a name also duplicates its required file above.
        if let Some(index) = index {
            self.sampleNameToVcfIndexPath.insert(sample.into(), index.into());
        }
        Ok(())
    }

    pub fn getVCFForSample(&self, sample: &str) -> Option<&str> {
        self.sampleNameToVcfPath.get(sample).map(String::as_str)
    }

    pub fn getVCFIndexForSample(&self, sample: &str) -> Option<&str> {
        self.sampleNameToVcfIndexPath.get(sample).map(String::as_str)
    }

    pub fn getVCFForSampleAsPath(&self, sample: &str) -> HtsResult<Option<PathBuf>> {
        self.getVCFForSample(sample).map(resolve).transpose()
    }

    pub fn getVCFIndexForSampleAsPath(&self, sample: &str) -> HtsResult<Option<PathBuf>> {
        self.getVCFIndexForSample(sample).map(resolve).transpose()
    }

    pub fn getNumSamples(&self) -> usize {
        self.sampleNameToVcfPath.len()
    }

    pub fn indicesSpecified(&self) -> bool {
        !self.sampleNameToVcfIndexPath.is_empty()
    }

    pub fn getSampleNamesInSortedOrder(&self) -> Vec<&str> {
        let mut names: Vec<_> = self.sampleNameToVcfPath.keys().map(String::as_str).collect();
        names.sort_unstable_by(|a, b| compareNames(a, b));
        names
    }

    pub fn getSampleNameToVcfPath(&self) -> Vec<(&str, &str)> {
        let mut entries: Vec<_> = self
            .sampleNameToVcfPath
            .iter()
            .map(|(name, path)| (name.as_str(), path.as_str()))
            .collect();
        entries.sort_unstable_by(|a, b| compareNames(a.0, b.0));
        entries
    }

    pub(crate) fn intoSortedPaths(self) -> (Vec<(String, String)>, HashMap<String, String>) {
        let mut entries: Vec<_> = self.sampleNameToVcfPath.into_iter().collect();
        entries.sort_unstable_by(|a, b| compareNames(&a.0, &b.0));
        (entries, self.sampleNameToVcfIndexPath)
    }
}

fn resolve(raw: &str) -> HtsResult<PathBuf> {
    Ok(GATKPath::new(raw)?.toPath()?.to_owned())
}
