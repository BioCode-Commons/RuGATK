//! Clustering-specific table columns. Column positions follow the input header.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, sv_clustering_parameters::ClusteringParameters,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufRead, BufReader},
};
const COLUMNS: [&str; 5] = [
    "NAME",
    "RECIPROCAL_OVERLAP",
    "SIZE_SIMILARITY",
    "BREAKEND_WINDOW",
    "SAMPLE_OVERLAP",
];
pub(crate) fn tableParser(path: &str) -> HtsResult<HashMap<String, ClusteringParameters>> {
    let input = HtsPath::new(path).map_err(user)?;
    let io = |err: std::io::Error| {
        let mut error = exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            "IO error while reading config table",
        );
        if err.kind() == std::io::ErrorKind::NotFound {
            error.1.push_str(&format!(
                "\nCaused by: java.nio.file.NoSuchFileException: {path}"
            ));
        }
        error
    };
    let file = File::open(input.toPath().map_err(user)?).map_err(io)?;
    let mut result = HashMap::new();
    let mut indices: Option<[usize; 5]> = None;
    for (lineNumber, line) in BufReader::new(file).lines().enumerate() {
        let line = line.map_err(io)?;
        if line.starts_with('#') {
            continue;
        }
        let cols: Vec<_> = line.split('\t').collect();
        let bad = |detail: String| {
            user(format!(
                "Bad input: format error in '{path}' at line {}: {detail}",
                lineNumber + 1
            ))
        };
        if let Some([n, o, s, w, a]) = indices {
            if cols.len() != COLUMNS.len() {
                return Err(bad(format!(
                    "Expected {} columns but found {}",
                    COLUMNS.len(),
                    cols.len()
                )));
            }
            let read = |i: usize| {
                double::parseDouble(&JStr::from(cols[i]))
                    .map_err(|_| bad(format!("invalid double: {}", cols[i])))
            };
            let width = cols[w]
                .parse()
                .map_err(|_| bad(format!("invalid integer: {}", cols[w])))?;
            result.insert(
                cols[n].to_owned(),
                ClusteringParameters::new(read(o)?, read(s)?, width, read(a)?),
            );
        } else {
            let mut ix = [0usize; 5];
            for (index, col) in COLUMNS.iter().enumerate() {
                ix[index] = cols
                    .iter()
                    .position(|h| h == col)
                    .ok_or_else(|| bad(format!("Missing column {col}")))?;
            }
            if cols.len() != ix.len() {
                return Err(bad(format!(
                    "Expected {} columns but found {}",
                    cols.len(),
                    cols.len()
                )));
            }
            indices = Some(ix);
        }
    }
    Ok(result)
}
