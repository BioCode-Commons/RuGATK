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

#[path = "AlleleFiltering/somatic.rs"]
pub(crate) mod somatic;

/// Low quality precedes strand imbalance. Equal qualities are visited in
/// reverse encounter order, exactly as in the upstream stable index sort.
#[allow(non_snake_case)]
fn firstBadAllele(
    rpl: &[i32],
    sor: &[f64],
    quality: f64,
    strand: f64,
    lone: bool,
) -> Option<usize> {
    let order = getSortedIndexList(rpl);
    if order.len() == 1 && !lone && rpl[0] <= -1 {
        return None;
    }
    order
        .iter()
        .rev()
        .copied()
        .find(|&i| f64::from(rpl[i]) > -quality)
        .or_else(|| order.iter().rev().copied().find(|&i| sor[i] > strand))
}
