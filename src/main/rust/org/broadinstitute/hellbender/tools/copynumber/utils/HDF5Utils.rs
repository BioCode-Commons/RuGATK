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

pub(crate) fn writeIntervals(
    file: &mut Writer,
    path: &str,
    records: &[SimpleCount],
) -> HtsResult<()> {
    // A count table is dictionary sorted. Reuse the previous ID for the
    // common case where a run of consecutive intervals shares its contig.
    let mut names = Vec::new();
    let mut by_name = HashMap::new();
    let mut last = None;
    let mut id = 0;
    let indices = records.iter().map(|r| {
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
    let starts = records.iter().map(|r| f64::from(r.getStart()));
    let ends = records.iter().map(|r| f64::from(r.getEnd()));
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
