//! Low-rank kernel segmentation and backward changepoint selection.
#![allow(non_snake_case)]
use crate::persistence_optimizer::PersistenceOptimizer;
#[cfg(feature = "htsjdk-jni")]
use crate::{
    contamination_math as api,
    logging_utils::log,
    reference_types::{Failure, HtsResult},
};
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;

#[cfg(feature = "jvm-free")]
use crate::failure::{Failure, HtsResult};
#[path = "KernelSegmenter/native.rs"]
mod native;
#[cfg(feature = "jvm-free")]
use native as api;
#[cfg(feature = "jvm-free")]
pub(crate) use native::{double_cmp, findChangepoints};

#[cfg(feature = "htsjdk-jni")]
const LOGGER: &str =
    "org.broadinstitute.hellbender.tools.copynumber.utils.segmentation.KernelSegmenter";
const RANDOM_SEED: i64 = 1216;
const EPSILON: f64 = 1e-10;
#[cfg(feature = "htsjdk-jni")]
type Kernel = fn(&f64, &f64) -> f64;

struct Matrix {
    values: Vec<f64>,
    columns: usize,
}
impl Matrix {
    fn row(&self, i: usize) -> &[f64] {
        &self.values[i * self.columns..(i + 1) * self.columns]
    }
    fn height(&self) -> usize {
        self.values.len() / self.columns
    }
}

fn calculateKernelApproximationDiagonal(z: &Matrix) -> Vec<f64> {
    // Commons Math ArrayRealVector.getNorm accumulates squares in encounter order.
    z.values
        .chunks_exact(z.columns)
        .map(|row| {
            let norm = row.iter().fold(0., |v, x| v + x * x).sqrt();
            norm * norm
        })
        .collect()
}
struct Cost {
    d: f64,
    w: Vec<f64>,
    v: f64,
    c: f64,
}
impl Cost {
    fn add(&mut self, i: usize, z: &Matrix, diagonal: &[f64]) {
        self.d += diagonal[i];
        let mut dot = 0.;
        for (&x, w) in z.row(i).iter().zip(&mut self.w) {
            dot += x * *w;
            *w += x;
        }
        self.v += 2. * dot + diagonal[i];
    }
    fn remove(&mut self, i: usize, z: &Matrix, diagonal: &[f64]) {
        self.d -= diagonal[i];
        let mut dot = 0.;
        for (&x, w) in z.row(i).iter().zip(&mut self.w) {
            dot += x * *w;
            *w -= x;
        }
        self.v += -2. * dot + diagonal[i];
    }
}
fn calculateSegmentCost(start: usize, end: usize, z: &Matrix, diagonal: &[f64]) -> Cost {
    let n = z.height();
    let row = z.row(start);
    let mut cost = Cost {
        d: diagonal[start],
        w: row.to_vec(),
        v: api::stream_sum(row.iter().map(|w| w * w)),
        c: 0.,
    };
    let len = if end >= start {
        end - start + 1
    } else {
        n - start + end + 1
    };
    for offset in 1..len {
        cost.add((start + offset) % n, z, diagonal);
    }
    cost.c = cost.d - cost.v / (len as f64);
    cost
}
fn calculateWindowCosts(z: &Matrix, diag: &[f64], windowSize: usize) -> Vec<f64> {
    let n = z.height();
    let mut start = (n + 1 - windowSize) % n;
    let mut end = windowSize % n;
    let mut left = calculateSegmentCost(start, 0, z, diag);
    let mut right = calculateSegmentCost(1, end, z, diag);
    let mut total = calculateSegmentCost(start, end, z, diag);
    let mut windowCosts = vec![0.; n];
    windowCosts[0] = left.c + right.c - total.c;
    let reciprocal = 1. / (windowSize as f64);
    for center in 0..n {
        let next = (center + 1) % n;
        let endNext = (end + 1) % n;
        left.remove(start, z, diag);
        left.add(next, z, diag);
        left.c = left.d - left.v * reciprocal;
        right.remove(next, z, diag);
        right.add(endNext, z, diag);
        right.c = right.d - right.v * reciprocal;
        total.remove(start, z, diag);
        total.add(endNext, z, diag);
        total.c = total.d - 0.5 * total.v * reciprocal;
        windowCosts[next] = left.c + right.c - total.c;
        start = (start + 1) % n;
        end = endNext;
    }
    windowCosts
}
fn findChangepointCandidates(
    #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
    z: &Matrix,
    diagonal: &[f64],
    max: usize,
    windows: &[usize],
) -> HtsResult<Vec<usize>> {
    let mut candidates = Vec::new();
    let n = z.height();
    for &w in windows {
        #[cfg(feature = "htsjdk-jni")]
        log(
            env,
            LOGGER,
            "debug",
            &format!("Calculating local changepoints costs for window size {w}..."),
        )?;
        if 2 * w > n {
            #[cfg(feature = "htsjdk-jni")]
            log(env,LOGGER,"warn",&format!("Number of points needed to calculate local changepoint costs (2 * window size = {}) exceeds number of data points ({n}).  Local changepoint costs will not be calculated for this window size.",2*w))?;
            continue;
        }
        let costs = calculateWindowCosts(z, diagonal, w);
        #[cfg(feature = "htsjdk-jni")]
        log(
            env,
            LOGGER,
            "debug",
            &format!("Finding local minima of local changepoint costs for window size {w}..."),
        )?;
        let minima = PersistenceOptimizer::new(&costs).map_err(|msg| Failure(3, msg.into()))?;
        candidates.extend(
            minima
                .getMinimaIndices()
                .iter()
                .copied()
                .filter(|&i| i != 0 && i != n - 1)
                .take(max),
        );
    }
    #[cfg(feature = "htsjdk-jni")]
    if candidates.is_empty() {
        log(env,LOGGER,"warn","No changepoint candidates were found.  The specified window sizes may be inappropriate, or there may be insufficient data points.")?;
    }
    Ok(candidates)
}

struct Segment {
    start: usize,
    end: usize,
    cost: f64,
}
fn selectChangepoints(
    #[cfg(feature = "htsjdk-jni")] env: &mut JNIEnv,
    mut candidates: Vec<usize>,
    max: usize,
    linear: f64,
    logLinear: f64,
    z: &Matrix,
    d: &[f64],
) -> HtsResult<Vec<usize>> {
    let n = z.height();
    #[cfg(feature = "htsjdk-jni")]
    use crate::genotype_math::jdk_log as logarithm;
    #[cfg(feature = "jvm-free")]
    use commons_math::special::natural_log as logarithm;
    let logs = (0..=max.min(candidates.len()))
        .map(|i| logarithm(n as f64 / (i as f64 + EPSILON)));
    let penalties = logs
        .into_iter()
        .enumerate()
        .map(|(i, l)| linear * i as f64 + logLinear * i as f64 * l)
        .collect::<Vec<_>>();
    candidates.sort_unstable();
    candidates.dedup();
    let mut segments = Vec::new();
    let mut start = 0;
    for end in candidates.into_iter().chain(std::iter::once(n - 1)) {
        segments.push(Segment {
            start,
            end,
            cost: calculateSegmentCost(start, end, z, d).c,
        });
        start = (end + 1).min(n - 1);
    }
    let mut totals = vec![api::stream_sum(segments.iter().map(|s| s.cost))];
    let mut changes = Vec::new();
    let pairCost = |left: &Segment, right: &Segment| {
        let merged = calculateSegmentCost(left.start, right.end, z, d).c;
        (merged, left.cost + right.cost - merged)
    };
    let mut pairs = segments
        .windows(2)
        .map(|s| pairCost(&s[0], &s[1]))
        .collect::<Vec<_>>();
    while !pairs.is_empty() {
        let mut i = 0;
        for j in 1..pairs.len() {
            if api::double_cmp(pairs[j].1, pairs[i].1).is_gt() {
                i = j;
            }
        }
        let change = segments[i].end;
        let end = segments.remove(i + 1).end;
        let merged = pairs.remove(i).0;
        segments[i].end = end;
        segments[i].cost = merged;
        if i > 0 {
            pairs[i - 1] = pairCost(&segments[i - 1], &segments[i]);
        }
        if i + 1 < segments.len() {
            pairs[i] = pairCost(&segments[i], &segments[i + 1]);
        }
        totals.push(api::stream_sum(segments.iter().map(|s| s.cost)));
        changes.push(change);
    }
    totals.reverse();
    changes.reverse();
    let mut optimal = 0;
    for i in 1..=max.min(changes.len()) {
        if api::double_cmp(
            totals[i] + penalties[i],
            totals[optimal] + penalties[optimal],
        )
        .is_lt()
        {
            optimal = i;
        }
    }
    #[cfg(feature = "htsjdk-jni")]
    log(
        env,
        LOGGER,
        "info",
        &format!("Found {optimal} changepoints after applying the changepoint penalty."),
    )?;
    changes.truncate(optimal);
    Ok(changes)
}

#[cfg(feature = "htsjdk-jni")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn findChangepoints(
    env: &mut JNIEnv,
    data: &[f64],
    max: usize,
    kernel: Kernel,
    dimension: usize,
    windows: &[usize],
    linear: f64,
    logLinear: f64,
    sortByIndex: bool,
) -> HtsResult<Vec<usize>> {
    if dimension == 0 {
        return Err(Failure(
            3,
            "Dimension of kernel approximation must be positive.".into(),
        ));
    }
    if windows.is_empty() {
        return Err(Failure(
            3,
            "At least one window size must be provided.".into(),
        ));
    }
    if windows.contains(&0) {
        return Err(Failure(3, "Window sizes must all be positive.".into()));
    }
    if windows
        .iter()
        .enumerate()
        .any(|(i, x)| windows[..i].contains(x))
    {
        return Err(Failure(3, "Window sizes must all be unique.".into()));
    }
    if linear < 0.0 || linear.is_nan() {
        return Err(Failure(3, "Linear factor for the penalty on the number of changepoints per chromosome must be non-negative.".into()));
    }
    if logLinear < 0.0 || logLinear.is_nan() {
        return Err(Failure(3, "Log-linear factor for the penalty on the number of changepoints per chromosome must be non-negative.".into()));
    }
    if max == 0 {
        log(
            env,
            LOGGER,
            "warn",
            "No changepoints were requested, returning an empty list...",
        )?;
        return Ok(vec![]);
    }
    if data.is_empty() {
        log(
            env,
            LOGGER,
            "warn",
            "No data points were provided, returning an empty list...",
        )?;
        return Ok(vec![]);
    }
    log(
        env,
        LOGGER,
        "debug",
        &format!(
            "Finding up to {max} changepoints in {} data points...",
            data.len()
        ),
    )?;
    log(
        env,
        LOGGER,
        "debug",
        "Calculating low-rank approximation to kernel matrix...",
    )?;
    let z = native::calculateReducedObservationMatrix(
        data, kernel, dimension, |level, message| log(env, LOGGER, level, &message.to_string()),
    )?;
    let diagonal = calculateKernelApproximationDiagonal(&z);
    log(
        env,
        LOGGER,
        "debug",
        &format!("Finding changepoint candidates for all window sizes {windows:?}..."),
    )?;
    let candidates = findChangepointCandidates(env, &z, &diagonal, max, windows)?;
    log(
        env,
        LOGGER,
        "debug",
        "Performing backward model selection on changepoint candidates...",
    )?;
    let mut selected = selectChangepoints(env, candidates, max, linear, logLinear, &z, &diagonal)?;
    if sortByIndex {
        selected.sort_unstable();
    }
    Ok(selected)
}
