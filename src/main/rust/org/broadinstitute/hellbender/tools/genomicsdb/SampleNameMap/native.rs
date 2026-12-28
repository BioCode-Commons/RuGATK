//! The local GenomicsDB importer consumes SampleNameMap once, in the order
//! returned by the Java TreeMap. Do not use the insertion order for row IDs.
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::{collections::HashMap, fs, io, path::Path};

#[derive(Default)]
pub struct SampleNameMap {
    sampleNameToVcfPath: HashMap<String, String>,
    sampleNameToVcfIndexPath: HashMap<String, String>,
}

fn badInput(reason: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, format!("Bad input: {reason}"))
}

fn trim(value: &str) -> &str {
    value.trim_matches(|c| c <= '\u{20}')
}

// BufferedReader.readLine recognizes LF, CR and CRLF. A trailing terminator
// does not add a row. Retain actual empty rows and trailing tabs for errors.
fn nextLine<'a>(rows: &mut &'a str) -> Option<&'a str> {
    let source = *rows;
    if source.is_empty() {
        return None;
    }
    if let Some(end) = source.find(['\n', '\r']) {
        let (line, tail) = source.split_at(end);
        *rows = tail.strip_prefix("\r\n").unwrap_or(&tail[1..]);
        Some(line)
    } else {
        *rows = "";
        Some(source)
    }
}

impl SampleNameMap {
    pub fn new() -> Self { Self::default() }

    fn sampleNameIsLegal(sample: &str) -> bool {
        !sample.is_empty() && trim(sample) == sample
    }

    pub(crate) fn loadSampleNameMapFile(
        path: &Path, mut check: impl FnMut(&str, &str, Option<&str>) -> io::Result<()>,
    ) -> io::Result<Self> {
        // Complete the UTF-8 read before validating rows, as Files.readAllLines
        // does. Each row and field is then a slice of the same buffer.
        let contents = fs::read_to_string(path).map_err(|cause| {
            let name = path.to_str().and_then(|s| HtsPath::new(s).ok())
                .map(|p| p.getURI().to_owned()).unwrap_or_else(|| path.display().to_string());
            io::Error::new(cause.kind(), format!(
                "Couldn't read file {name}. Error was: exception while reading sample->filename mapping file"
            ))
        })?;
        let mut rows = contents.as_str();
        if rows.is_empty() {
            return Err(badInput("At least 1 sample is required but none were found in the sample mapping file"));
        }
        let mut map = Self::new();
        while let Some(line) = nextLine(&mut rows) {
            let mut fields = line.split('\t');
            let sample = fields.next().unwrap();
            let file = fields.next().map(trim);
            let index = fields.next().map(trim);
            if file.is_none() || fields.next().is_some() {
                let count = line.split('\t').count();
                return Err(badInput(format_args!(
                    "Sample name map file must have 2 or 3 fields per line in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\nbut found line: \"{line}\" with {count} fields"
                )));
            }
            let file = file.unwrap();
            if !Self::sampleNameIsLegal(sample) || file.is_empty() {
                return Err(badInput(format_args!(
                    "Sample name map file must have lines in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\n but found line: '{line}'\nValid sample names must be non-empty strings that cannot begin or end with whitespace and valid file names must be non-empty and not all whitespace"
                )));
            }
            if index == Some("") {
                return Err(badInput(format_args!(
                    "Found a line in the sample name map file with an empty or all-whitespace value for the index:\n\"{line}\""
                )));
            }
            if let Some(previous) = map.sampleNameToVcfPath.insert(sample.to_owned(), file.to_owned()) {
                return Err(badInput(format_args!(
                    "Found two mappings for the same sample: {sample}\n{file}\n{previous}"
                )));
            }
            if let Some(index) = index {
                if let Some(previous) = map.sampleNameToVcfIndexPath.insert(sample.to_owned(), index.to_owned()) {
                    return Err(badInput(format_args!(
                        "Found two indices for the same sample: {sample}\n{index}\n{previous}"
                    )));
                }
            }
            check(sample, file, index)?;
        }
        Ok(map)
    }

    pub fn addSample(&mut self, sample: &str, path: &str) -> io::Result<()> {
        self.addSampleWithIndex(sample, path, None)
    }

    pub fn addSampleWithIndex(
        &mut self, sample: &str, path: &str, index: Option<&str>,
    ) -> io::Result<()> {
        if !Self::sampleNameIsLegal(sample) {
            return Err(badInput(format_args!(
                "Sample name {sample} is not legal. Sample names must be non-empty and not contain leading or trailing whitespace"
            )));
        }
        if let Some(previous) = self.sampleNameToVcfPath.insert(sample.to_owned(), path.to_owned()) {
            return Err(badInput(format_args!(
                "Duplicate sample: {sample}. Sample was found in both {path} and {previous}."
            )));
        }
        if let Some(index) = index {
            if let Some(previous) = self.sampleNameToVcfIndexPath.insert(sample.to_owned(), index.to_owned()) {
                return Err(badInput(format_args!(
                    "For sample {sample}, attempted to specify multiple indices: {index} and {previous}"
                )));
            }
        }
        Ok(())
    }

    pub fn getNumSamples(&self) -> usize { self.sampleNameToVcfPath.len() }
    pub fn indicesSpecified(&self) -> bool { !self.sampleNameToVcfIndexPath.is_empty() }
    pub fn getVCFForSample(&self, sample: &str) -> Option<&str> {
        self.sampleNameToVcfPath.get(sample).map(String::as_str)
    }
    pub fn getVCFIndexForSample(&self, sample: &str) -> Option<&str> {
        self.sampleNameToVcfIndexPath.get(sample).map(String::as_str)
    }

    // Sorting once at the point where row order becomes observable avoids
    // duplicating path strings. Java String.compareTo compares UTF-16 units.
    pub(crate) fn intoSortedMappings(self) -> (Vec<(String, String)>, HashMap<String, String>) {
        let mut samples: Vec<_> = self.sampleNameToVcfPath.into_iter().collect();
        if samples.iter().all(|(sample, _)| sample.is_ascii()) {
            samples.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        } else {
            samples.sort_unstable_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        }
        (samples, self.sampleNameToVcfIndexPath)
    }
}
