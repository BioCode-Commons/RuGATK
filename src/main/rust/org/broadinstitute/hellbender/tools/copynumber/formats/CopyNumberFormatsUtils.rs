//! Formatting and SAM-prefixed column header discovery for copy-number tables.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::{illegalArgument, validateIntervals},
    simple_interval::{Locatable, SimpleInterval},
    simple_sample_metadata::SimpleSampleMetadata,
};
use crate::{failure::HtsResult, variant_walker::native::user};
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, IOUtil};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMSequenceDictionary, SAMTextHeaderCodec};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{collections::HashSet, path::Path};

pub const COMMENT_PREFIX: &str = "@";
pub const DOUBLE_FORMAT: &str = "%.6f";

pub fn formatDouble(value: f64) -> String {
    crate::annotation_utils_native::formatDecimals::<6>(value)
}

pub(crate) fn validateLocatables<T: Locatable>(
    records: &[T],
    dict: &SAMSequenceDictionary,
) -> HtsResult<()> {
    let contigs = dict
        .getSequences()
        .iter()
        .filter_map(|r| {
            Some((
                r.getSequenceName()?.to_owned(),
                (r.getSequenceIndex(), r.getSequenceLength()),
            ))
        })
        .collect();
    validateIntervals(records, &contigs, false)
}

/// The interval-only and integer-count collections share the same coordinate
/// decoder. Mandatory columns are looked up by name. Input order is checked,
/// never repaired by sorting a file with inconsistent record order.
pub(crate) fn readLocatables<T: Locatable>(
    path: &Path,
    countColumn: bool,
    decode: impl Fn(SimpleInterval, Option<i32>) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    if countColumn {
        readTable(path, true, ["COUNT"], |interval, row| {
            decode(interval, Some(integer(row[0])?))
        })
    } else {
        readTable(path, false, [], |interval, _| decode(interval, None))
    }
}

pub(crate) fn integer(text: &str) -> HtsResult<i32> {
    parseInt(&JStr::from(text)).map_err(|_| user(format!("Bad input: invalid integer {text}")))
}

pub(crate) fn floating(text: &str) -> HtsResult<f64> {
    rupicard_jdk::java::lang::double::parseDouble(&JStr::from(text))
        .map_err(|_| user(format!("Bad input: invalid floating point value {text}")))
}

/// Keep file-order validation separate from the in-memory constructor, which
/// sorts records. All projections share the SAM header and interval decoder.
pub(crate) fn readTable<T: Locatable, const N: usize>(
    path: &Path,
    sampleRequired: bool,
    required: [&str; N],
    decode: impl Fn(SimpleInterval, &[&str]) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    let required: Vec<_> = ["CONTIG", "START", "END"]
        .into_iter()
        .chain(required)
        .collect();
    let (header, sample, records) =
        readRecords(path, sampleRequired, &required, |row, indices| {
            let interval = SimpleInterval::new(
                Some(row[indices[0]]),
                integer(row[indices[1]])?,
                integer(row[indices[2]])?,
            )
            .map_err(user)?;
            let values: [&str; N] = std::array::from_fn(|i| row[indices[i + 3]]);
            decode(interval, &values)
        })?;
    validateLocatables(&records, header.getSequenceDictionary())?;
    Ok((header, sample, records))
}

pub(crate) fn readRecords<T>(
    path: &Path,
    sampleRequired: bool,
    required: &[&str],
    decode: impl Fn(&[&str], &[usize]) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    readNumberedRecords(path, sampleRequired, required, |row, indices, _| {
        decode(row, indices)
    })
}

// DataLine.append(double) writes integer values without a decimal suffix.
pub(crate) fn dataLineDouble(value: f64) -> String {
    let integer = value as i64;
    if integer as f64 == value {
        integer.to_string()
    } else {
        rupicard_jdk::java::lang::double::toString(value)
    }
}

pub(crate) fn readNumberedRecords<T>(
    path: &Path,
    sampleRequired: bool,
    required: &[&str],
    decode: impl Fn(&[&str], &[usize], i32) -> HtsResult<T>,
) -> HtsResult<(SAMFileHeader, Option<SimpleSampleMetadata>, Vec<T>)> {
    let mut reader = BufferedLineReader::new(IOUtil::openFileForReading(path).map_err(user)?);
    let header = SAMTextHeaderCodec::new()
        .decode(&mut reader, path.to_str())
        .map_err(user)?;
    let sample = sampleRequired
        .then(|| SimpleSampleMetadata::fromHeader(&header))
        .transpose()?;
    let names = reader
        .readLine()
        .map_err(user)?
        .ok_or_else(|| user("Bad input: Missing column header."))?;
    let columns: Vec<_> = names.split('\t').collect();
    if columns.iter().collect::<HashSet<_>>().len() != columns.len() {
        return Err(user("Bad input: Column headers must all be unique."));
    }
    let mut missing: Vec<_> = required
        .iter()
        .copied()
        .filter(|s| !columns.contains(s))
        .collect();
    if !missing.is_empty() {
        // TableUtils.checkMandatoryColumns iterates the mandatory Java HashSet
        // in bucket order. Header names use String.hashCode over UTF-16 units.
        let capacity = ((required.len() * 4 / 3) + 1).max(16).next_power_of_two();
        missing.sort_by_key(|s| {
            let h = s
                .encode_utf16()
                .fold(0_u32, |h, c| h.wrapping_mul(31).wrapping_add(u32::from(c)));
            ((h ^ (h >> 16)) as usize) & (capacity - 1)
        });
        return Err(user(format!(
            "Bad input: Bad header in file.  Not all mandatory columns are present.  Missing: {}",
            missing.join(", ")
        )));
    }
    let index = |name| {
        columns
            .iter()
            .position(|&s| s == name)
            .ok_or_else(|| illegalArgument(format!("Missing mandatory column {name}.")))
    };
    let indices = required
        .iter()
        .copied()
        .map(index)
        .collect::<HtsResult<Vec<_>>>()?;
    let mut records = Vec::new();
    while let Some(line) = reader.readLine().map_err(user)? {
        if line.is_empty() || line.starts_with(COMMENT_PREFIX) {
            continue;
        }
        let row: Vec<_> = line.split('\t').collect();
        if row.len() != columns.len() {
            return Err(user(format!(
                "Bad input: expected {} columns, found {}.",
                columns.len(),
                row.len()
            )));
        }
        records.push(decode(&row, &indices, reader.getLineNumber())?);
    }
    Ok((header, sample, records))
}

pub fn readColumnsFromHeader(inputFile: &Path) -> HtsResult<Vec<String>> {
    let mut reader = BufferedLineReader::new(IOUtil::openFileForReading(inputFile).map_err(user)?);
    while let Some(line) = reader.readLine().map_err(user)? {
        if line.starts_with(COMMENT_PREFIX) || line.trim().is_empty() {
            continue;
        }
        let columns: Vec<_> = line
            .trim_end_matches('\t')
            .split('\t')
            .map(str::to_owned)
            .collect();
        if columns.iter().collect::<HashSet<_>>().len() != columns.len() {
            return Err(user("Bad input: Column headers must all be unique."));
        }
        return Ok(columns);
    }
    Err(user(format!(
        "Bad input: The input file {} does not have a header (starting with comment character {COMMENT_PREFIX}).",
        inputFile.display()
    )))
}
