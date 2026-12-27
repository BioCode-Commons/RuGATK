//! The default tab-delimited locatable-table configuration used by copy-number tools.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{util::BufferedLineReader, SAMFileHeader, SAMTextHeaderCodec};
use rupicard_jdk::java::{
    lang::{integer::parseInt, j_str::JStr},
    util::properties::Properties,
};

pub const SAM_FILE_HEADER_START: &str = "@HD\tVN:";

pub struct XsvLocatableTableCodec {
    header: Vec<String>,
    positions: [usize; 3],
    preambleLineStart: char,
    currentLine: usize,
    hasFirstRecordBeenRead: bool,
}

pub fn columns(config: &[u8]) -> HtsResult<[String; 3]> {
    let mut properties = Properties::new();
    properties
        .load(config)
        .map_err(|_| user("Bad input: Could not read annotated interval configuration."))?;
    let get = |name: &str| {
        properties
            .getProperty(&JStr::from(name))
            .ok_or_else(|| {
                user(format!(
                    "Bad input: Missing annotated interval property {name}"
                ))
            })?
            .to_rust_string()
            .map_err(user)
    };
    if get("xsv_delimiter")? != "\t" {
        return Err(Failure(
            69,
            "Only tab-delimited annotated interval tables are supported.".into(),
        ));
    }
    Ok([
        get("contig_column")?,
        get("start_column")?,
        get("end_column")?,
    ])
}

fn determineColumnNameToUse(header: &[String], candidates: &str) -> HtsResult<usize> {
    candidates
        .split(',')
        .find_map(|c| header.iter().position(|h| h == c))
        .ok_or_else(|| {
            user(format!(
                "Bad input: Input did not contain any headers from the list: {candidates}"
            ))
        })
}

pub fn renderSamFileHeader(preamble: &[String], prefix: char) -> HtsResult<SAMFileHeader> {
    let lines = if prefix == '@' {
        preamble.join("\n")
    } else {
        String::new()
    };
    let mut sam = SAMTextHeaderCodec::new()
        .decode(&mut BufferedLineReader::fromString(&lines), None)
        .map_err(user)?;
    if prefix == '#' {
        for line in preamble {
            sam.addComment(line.strip_prefix('#').unwrap_or(line));
        }
    }
    Ok(sam)
}

impl XsvLocatableTableCodec {
    pub fn readActualHeader(
        input: &mut impl Iterator<Item = std::io::Result<String>>,
        config: &[u8],
    ) -> HtsResult<(Self, SAMFileHeader)> {
        let mut preamble = Vec::new();
        let mut prefix = '#';
        for line in input.by_ref() {
            let line = line.map_err(user)?;
            if preamble.is_empty() && line.starts_with(SAM_FILE_HEADER_START) {
                prefix = '@';
            }
            if line.starts_with(prefix) {
                preamble.push(line);
                continue;
            }
            let header: Vec<String> = line
                .trim_end_matches('\t')
                .split('\t')
                .map(String::from)
                .collect();
            for (i, name) in header.iter().enumerate() {
                if let Some(j) = header[..i].iter().position(|s| s == name) {
                    return Err(Failure(3, format!("java.lang.IllegalStateException: Duplicate key {name} (attempted merging values {j} and {i})")));
                }
            }
            let [contig, start, end] = columns(config)?;
            let positions = [
                determineColumnNameToUse(&header, &contig)?,
                determineColumnNameToUse(&header, &start)?,
                determineColumnNameToUse(&header, &end)?,
            ];
            let sam = renderSamFileHeader(&preamble, prefix)?;
            return Ok((
                Self {
                    header,
                    positions,
                    preambleLineStart: prefix,
                    currentLine: preamble.len() + 1,
                    hasFirstRecordBeenRead: false,
                },
                sam,
            ));
        }
        Err(user(
            "Bad input: Given file is malformed - does not contain a header!",
        ))
    }

    pub fn locationColumns(&self) -> [String; 3] {
        self.positions.map(|i| self.header[i].clone())
    }

    pub fn getHeaderWithoutLocationColumns(&self) -> Vec<JStr> {
        self.header
            .iter()
            .enumerate()
            .filter(|(i, _)| !self.positions.contains(i))
            .map(|(_, name)| JStr::from(name.as_str()))
            .collect()
    }

    pub fn decode<'a>(
        &mut self,
        line: &'a str,
    ) -> HtsResult<Option<(SimpleInterval, Vec<&'a str>)>> {
        self.currentLine += 1;
        if line.starts_with(self.preambleLineStart) {
            return Ok(None);
        }
        let mut values: Vec<_> = line.trim_end_matches('\t').split('\t').collect();
        if !line.is_empty() && line.trim_end_matches('\t').is_empty() {
            return Err(user(format!(
                "Bad input: XSV file has a line with no delimiter at line number: {}",
                self.currentLine
            )));
        }
        if !self.hasFirstRecordBeenRead && values == self.header {
            return Ok(None);
        }
        self.hasFirstRecordBeenRead = true;
        values.resize(self.header.len(), "");
        let [c, s, e] = self.positions;
        let coord = |v: &str| {
            parseInt(&JStr::from(v)).map_err(|_| {
                Failure(
                    3,
                    format!("java.lang.NumberFormatException: For input string: \"{v}\""),
                )
            })
        };
        let region = SimpleInterval::new(Some(values[c]), coord(values[s])?, coord(values[e])?)
            .map_err(illegalArgument)?;
        let other = values
            .into_iter()
            .enumerate()
            .filter(|(i, _)| !self.positions.contains(i))
            .map(|(_, v)| v)
            .collect();
        Ok(Some((region, other)))
    }
}

#[path = "../XsvTableFeature.rs"]
mod feature;
use feature::XsvTableFeature;

impl XsvLocatableTableCodec {
    /// Funcotator permits numeric column selectors in addition to names.
    /// Keep this separate from the default annotated-interval configuration.
    pub(crate) fn readDataSourceHeader(
        input: &mut impl Iterator<Item = std::io::Result<String>>,
        name: &str,
        config: &[u8],
    ) -> HtsResult<Self> {
        let mut prefix = '#';
        for (i, line) in input.enumerate() {
            let line = line.map_err(user)?;
            if i == 0 && line.starts_with(SAM_FILE_HEADER_START) {
                prefix = '@';
            }
            if line.starts_with(prefix) {
                continue;
            }
            let raw = line
                .trim_end_matches('\t')
                .split('\t')
                .map(String::from)
                .collect::<Vec<_>>();
            let header = raw
                .iter()
                .map(|s| format!("{name}_{s}"))
                .collect::<Vec<_>>();
            for (i, column) in header.iter().enumerate() {
                if let Some(j) = header[..i].iter().position(|s| s == column) {
                    return Err(Failure(3, format!("java.lang.IllegalStateException: Duplicate key {column} (attempted merging values {j} and {i})")));
                }
            }
            let determineFinalColumn = |key: &str| -> HtsResult<usize> {
                let key = key.trim();
                if !key.is_empty() && key.bytes().all(|b| b.is_ascii_digit()) {
                    let column = parseInt(&JStr::from(key)).map_err(|_| {
                        Failure(
                            3,
                            format!("java.lang.NumberFormatException: For input string: \"{key}\""),
                        )
                    })?;
                    if column as usize >= raw.len() {
                        return Err(Failure(3,format!("java.lang.IndexOutOfBoundsException: Index {column} out of bounds for length {}",raw.len())));
                    }
                    Ok(column as usize)
                } else {
                    determineColumnNameToUse(&raw, key)
                }
            };
            let [c, s, e] = columns(config)?;
            let [c, s, e] = [
                determineFinalColumn(&c)?,
                determineFinalColumn(&s)?,
                determineFinalColumn(&e)?,
            ];
            if c == s || c == e {
                return Err(user(format!("Bad input: Contig column: {} is the same as start or end column.  Start: {}  End: {}",header[c],header[s],header[e])));
            }
            return Ok(Self {
                header,
                positions: [c, s, e],
                preambleLineStart: prefix,
                currentLine: i + 1,
                hasFirstRecordBeenRead: false,
            });
        }
        Err(user(
            "Bad input: Given file is malformed - does not contain a header!",
        ))
    }

    pub(crate) fn decodeFeature<'a>(
        &mut self,
        line: &'a str,
    ) -> HtsResult<Option<XsvTableFeature<'a>>> {
        Ok(self
            .decode(line)?
            .map(|(location, values)| XsvTableFeature::new(location, values)))
    }
}
