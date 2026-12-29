//! Standalone integer index ordering from AlleleFiltering.

/// Return zero-based indices in ascending order of their signed values.
/// Equal values retain their input order. The indices can be used directly
/// with the original slice.
#[allow(non_snake_case)]
pub fn getSortedIndexList(values: &[i32]) -> Vec<usize> {
    let mut indices: Vec<_> = (0..values.len()).collect();
    indices.sort_by_key(|&i| values[i]);
    indices
}
