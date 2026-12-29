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
            map.insert(sample, file, index, true)?;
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
