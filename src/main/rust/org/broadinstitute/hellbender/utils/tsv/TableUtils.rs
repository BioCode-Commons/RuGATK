//! Shared TSV syntax and validation for the local reader and writer.
#![allow(non_snake_case)]
use crate::{failure::Failure, table_column_collection::TableColumnCollection};
use rupicard_jdk::java::util::hash_set::HashSet;

pub use crate::{table_reader_native::TableReader, table_writer::TableWriter};

pub const COLUMN_SEPARATOR: char = '\t';
pub const COLUMN_SEPARATOR_STRING: &str = "\t";
pub const COMMENT_PREFIX: &str = "#";
pub const QUOTE_CHARACTER: char = '"';
pub const QUOTE_STRING: &str = "\"";
pub const ESCAPE_CHARACTER: char = '\\';
pub const ESCAPE_STRING: &str = "\\";
pub const SAMPLE_METADATA_TAG: &str = "SAMPLE";

pub fn checkMandatoryColumns<E: From<Failure>>(
    columns: &TableColumnCollection<'_>,
    mandatoryColumns: &TableColumnCollection<'_>,
    formatExceptionFactory: impl FnOnce(String) -> E,
) -> Result<(), E> {
    if columns.containsAll(mandatoryColumns.names()) {
        return Ok(());
    }
    Err(formatExceptionFactory(missingColumnMessage(
        mandatoryColumns.names(), |name| columns.contains(name),
    )?))
}

pub(crate) fn missingColumnMessage(
    names: &[&str],
    present: impl Fn(&str) -> bool,
) -> Result<String, Failure> {
    // Sets.difference iterates the full mandatory set in its original
    // HashSet order. Building a set of just the missing keys changes it.
    let unsupported = |_| Failure(69, "Unsupported hash tree for mandatory TSV columns".into());
    let required = HashSet::fromCollection(names.iter().copied())
        .map_err(unsupported)?;
    let missing = required.iter().map_err(unsupported)?
        .copied()
        .filter(|name| !present(name))
        .collect::<Vec<_>>();
    Ok(format!(
        "Bad header in file.  Not all mandatory columns are present.  Missing: {}",
        missing.join(", ")
    ))
}

pub(crate) fn atFrame(mut error: Failure, class: &str, method: &str, line: i32) -> Failure {
    if error.0 == 3 {
        error.1.push_str(&format!(
            "\n\tat org.broadinstitute.hellbender.utils.tsv.{class}.{method}({class}.java:{line})"
        ));
    }
    error
}
