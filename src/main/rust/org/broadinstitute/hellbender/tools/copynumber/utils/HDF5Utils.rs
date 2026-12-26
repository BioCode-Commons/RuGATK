//! Interval representation shared by copy-number HDF5 tables.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    hdf5_file::{HDF5File, Writer},
    simple_count::SimpleCount,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use std::collections::HashMap;

pub const INTERVAL_CONTIG_NAMES_SUB_PATH: &str = "/indexed_contig_names";
pub const INTERVAL_MATRIX_SUB_PATH: &str = "/transposed_index_start_end";
pub const MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX: usize = (i32::MAX as usize) / 8;
pub const NUMBER_OF_ROWS_SUB_PATH: &str = "/num_rows";
pub const NUMBER_OF_COLUMNS_SUB_PATH: &str = "/num_columns";
pub const NUMBER_OF_CHUNKS_SUB_PATH: &str = "/num_chunks";
pub const CHUNK_INDEX_PATH_SUFFIX: &str = "/chunk_";

pub(crate) fn writeChunkedDoubleMatrix(
    file: &mut Writer,
    path: &str,
    matrix: &[Vec<f64>],
    maxChunkSize: usize,
) -> HtsResult<()> {
    use crate::copy_number_argument_validation_utils::illegalArgument;
    let numRows = matrix.len();
    let numColumns = matrix
        .first()
        .ok_or_else(|| illegalArgument("Matrix must contain at least one row."))?
        .len();
    if numColumns == 0 {
        return Err(illegalArgument("Matrix must contain at least one column."));
    }
    if !(1..=MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX).contains(&maxChunkSize) {
        return Err(illegalArgument(format!(
            "Maximum chunk size must be in [1, {MAX_NUMBER_OF_VALUES_PER_HDF5_MATRIX}]."
        )));
    }
    if numColumns > maxChunkSize {
        return Err(illegalArgument(format!(
            "Number of columns ({numColumns}) exceeds the maximum number of values allowed per chunk ({maxChunkSize}).")));
    }
    if matrix.iter().any(|row| row.len() != numColumns) {
        return Err(illegalArgument(
            "All rows of the matrix must have the same number of columns.",
        ));
    }
    let numRowsPerFilledChunk = maxChunkSize / numColumns;
    let numChunks = numRows.div_ceil(numRowsPerFilledChunk);
    if numChunks > 253 {
        return Err(crate::failure::Failure(
            69,
            "More than 253 chunks require a multilevel HDF5 symbol tree.".into(),
        ));
    }
    for (suffix, n) in [
        (NUMBER_OF_ROWS_SUB_PATH, numRows),
        (NUMBER_OF_COLUMNS_SUB_PATH, numColumns),
        (NUMBER_OF_CHUNKS_SUB_PATH, numChunks),
    ] {
        file.makeDoubleArray(&format!("{path}{suffix}"), &[n as f64])
            .map_err(user)?;
    }
    for (index, chunk) in matrix.chunks(numRowsPerFilledChunk).enumerate() {
        file.makeDoubleMatrix(
            &format!("{path}{CHUNK_INDEX_PATH_SUFFIX}{index}"),
            chunk.len(),
            numColumns,
            chunk.iter().flatten().copied(),
        )
        .map_err(user)?;
    }
    Ok(())
}

/// Each application-level chunk is a contiguous matrix of complete rows.
/// Validate the data against the metadata before accepting the matrix.
pub(crate) fn readChunkedDoubleMatrix(
    file: &HDF5File,
    filename: &std::path::Path,
    path: &str,
) -> HtsResult<Vec<Vec<f64>>> {
    let dimension = |suffix: &str| {
        let key = format!("{path}{suffix}");
        if !file.isPresent(&key).map_err(user)? {
            let full = std::path::absolute(filename).map_err(user)?;
            return Err(
                crate::copy_number_argument_validation_utils::illegalArgument(format!(
                    "HDF5 file {} does not contain a chunked matrix in path {path}.",
                    full.display()
                )),
            );
        }
        let size = file.readDouble(&key).map_err(user)?;
        if !(0.0..=f64::from(i32::MAX)).contains(&size) || size.fract() != 0.0 {
            return Err(user("Invalid HDF5 chunked matrix dimension"));
        }
        Ok(size as usize)
    };
    let numRows = dimension(NUMBER_OF_ROWS_SUB_PATH)?;
    let numColumns = dimension(NUMBER_OF_COLUMNS_SUB_PATH)?;
    let numChunks = dimension(NUMBER_OF_CHUNKS_SUB_PATH)?;
    // Allocate only after the underlying HDF5File has validated the chunk.
    let mut result = Vec::new();
    for chunkIndex in 0..numChunks {
        let chunk = file
            .readDoubleRows(&format!("{path}{CHUNK_INDEX_PATH_SUFFIX}{chunkIndex}"))
            .map_err(user)?;
        if chunk.len() > numRows - result.len() {
            return Err(user("Bad input: Matrix chunk contains too many rows."));
        }
        if chunk.iter().any(|row| row.len() != numColumns) {
            return Err(user(
                "Bad input: Matrix chunk does not contain expected number of columns.",
            ));
        }
        result.extend(chunk);
    }
    if result.len() != numRows {
        return Err(user(
            "Bad input: Matrix chunks do not contain expected total number of rows.",
        ));
    }
    Ok(result)
}

pub(crate) fn writeIntervals(
    file: &mut Writer,
    path: &str,
    records: &[SimpleCount],
) -> HtsResult<()> {
    writeSimpleIntervals(file, path, records.iter().map(SimpleCount::getInterval))
}

pub(crate) fn writeSimpleIntervals<'a>(
    file: &mut Writer,
    path: &str,
    records: impl ExactSizeIterator<Item = &'a SimpleInterval> + Clone,
) -> HtsResult<()> {
    // A count table is dictionary sorted. Reuse the previous ID for the
    // common case where a run of consecutive intervals shares its contig.
    let mut names = Vec::new();
    let mut by_name = HashMap::new();
    let mut last = None;
    let mut id = 0;
    let indices = records.clone().map(|r| {
        let name = r.getContig();
        if last != Some(name) {
            id = *by_name.entry(name).or_insert_with(|| {
                names.push(name);
                names.len() - 1
            });
            last = Some(name);
        }
        id as f64
    });
    let starts = records.clone().map(|r| f64::from(r.getStart()));
    let ends = records.clone().map(|r| f64::from(r.getEnd()));
    file.makeDoubleMatrix(
        &format!("{path}{INTERVAL_MATRIX_SUB_PATH}"),
        3,
        records.len(),
        indices.chain(starts).chain(ends),
    )
    .map_err(user)?;
    file.makeStringArray(&format!("{path}{INTERVAL_CONTIG_NAMES_SUB_PATH}"), &names)
        .map_err(user)
}

pub(crate) fn readIntervals(file: &HDF5File, path: &str) -> HtsResult<Vec<SimpleInterval>> {
    let names = file
        .readStringArray(&format!("{path}{INTERVAL_CONTIG_NAMES_SUB_PATH}"))
        .map_err(user)?;
    let m = file
        .readDoubleMatrix(&format!("{path}{INTERVAL_MATRIX_SUB_PATH}"), 3)
        .map_err(user)?;
    (0..m.cols)
        .map(|i| {
            let index = m.get(0, i).map_err(user)? as i32;
            let name = names
                .get(index as usize)
                .ok_or_else(|| user("Invalid HDF5 contig index"))?;
            SimpleInterval::new(
                Some(*name),
                m.get(1, i).map_err(user)? as i32,
                m.get(2, i).map_err(user)? as i32,
            )
            .map_err(user)
        })
        .collect()
}
