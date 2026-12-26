//! KernelSegmenter.java, native matrix construction for arbitrary observations.
#![allow(non_snake_case)]
use super::{
    calculateKernelApproximationDiagonal, findChangepointCandidates, selectChangepoints, Matrix,
    EPSILON, RANDOM_SEED,
};
use crate::{copy_number_argument_validation_utils::illegalArgument, failure::HtsResult};
use commons_math::linear::SingularValueDecomposition;
use rupicard_jdk::java::util::random::Random;
use std::cmp::Ordering;

pub(super) use crate::copy_ratio_segment::doubleStreamSum as stream_sum;

pub(crate) fn double_cmp(a: f64, b: f64) -> Ordering {
    // Java Double.compare makes all NaNs equal, after positive infinity.
    let canonical = |x: f64| if x.is_nan() { f64::NAN } else { x };
    canonical(a).total_cmp(&canonical(b))
}

fn calculateReducedObservationMatrix<T>(
    rng: &mut Random,
    data: &[T],
    kernel: impl Fn(&T, &T) -> f64,
    dimension: usize,
) -> HtsResult<Matrix> {
    let p = dimension.min(data.len());
    let n = i32::try_from(data.len()).map_err(illegalArgument)?;
    let mut sample = Vec::with_capacity(p);
    if p == data.len() {
        sample.extend(data.iter());
    } else {
        for _ in 0..p {
            let i = rng
                .nextIntBounded(n)
                .map_err(|_| illegalArgument("Invalid subsampling bound."))?;
            sample.push(&data[i as usize]);
        }
    }
    let mut symmetric = vec![vec![0.; p]; p];
    for i in 0..p {
        for j in 0..=i {
            let k = kernel(sample[i], sample[j]);
            symmetric[i][j] = k;
            symmetric[j][i] = k;
        }
    }
    let svd = SingularValueDecomposition::new(symmetric).map_err(illegalArgument)?;
    let inverse = svd
        .getSingularValues()
        .iter()
        .map(|value| 1. / (value.sqrt() + EPSILON))
        .collect::<Vec<_>>();
    let mut u = svd.getU().to_vec();
    for row in &mut u {
        for (x, scale) in row.iter_mut().zip(&inverse) {
            *x *= scale;
        }
    }
    // Each row of the reduced kernel only participates in its own product.
    // Accumulate the dot products in Array2DRowRealMatrix.multiply order.
    let mut values = vec![0.; data.len() * p];
    for (point, output) in data.iter().zip(values.chunks_exact_mut(p)) {
        for (subpoint, row) in sample.iter().zip(&u) {
            let weight = kernel(point, subpoint);
            for (value, component) in output.iter_mut().zip(row) {
                *value += weight * component;
            }
        }
    }
    Ok(Matrix { values, columns: p })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn findChangepoints<T>(
    data: &[T],
    max: usize,
    kernel: impl Fn(&T, &T) -> f64,
    dimension: usize,
    windows: &[usize],
    linear: f64,
    logLinear: f64,
    sortByIndex: bool,
) -> HtsResult<Vec<usize>> {
    if dimension == 0 {
        return Err(illegalArgument(
            "Dimension of kernel approximation must be positive.",
        ));
    }
    if windows.is_empty() {
        return Err(illegalArgument(
            "At least one window size must be provided.",
        ));
    }
    if windows.contains(&0) {
        return Err(illegalArgument("Window sizes must all be positive."));
    }
    if windows
        .iter()
        .enumerate()
        .any(|(i, x)| windows[..i].contains(x))
    {
        return Err(illegalArgument("Window sizes must all be unique."));
    }
    if !(linear >= 0.) {
        return Err(illegalArgument("Linear factor for the penalty on the number of changepoints per chromosome must be non-negative."));
    }
    if !(logLinear >= 0.) {
        return Err(illegalArgument("Log-linear factor for the penalty on the number of changepoints per chromosome must be non-negative."));
    }
    if max == 0 || data.is_empty() {
        return Ok(Vec::new());
    }
    let mut rng = Random::new(RANDOM_SEED);
    let z = calculateReducedObservationMatrix(&mut rng, data, kernel, dimension)?;
    let diagonal = calculateKernelApproximationDiagonal(&z);
    let candidates = findChangepointCandidates(&z, &diagonal, max, windows)?;
    let mut selected = selectChangepoints(candidates, max, linear, logLinear, &z, &diagonal)?;
    if sortByIndex {
        selected.sort_unstable();
    }
    Ok(selected)
}
