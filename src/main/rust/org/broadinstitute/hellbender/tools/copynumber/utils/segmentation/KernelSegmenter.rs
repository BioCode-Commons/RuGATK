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
use jni::{
    objects::{JDoubleArray, JObject},
    JNIEnv,
};

#[cfg(feature = "jvm-free")]
use crate::failure::{Failure, HtsResult};
#[cfg(feature = "jvm-free")]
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
type Kernel = fn(&mut JNIEnv, &[f64], &[f64]) -> HtsResult<Vec<f64>>;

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

#[cfg(feature = "htsjdk-jni")]
fn matrix<'j>(env: &mut JNIEnv<'j>, values: &[f64], width: usize) -> HtsResult<JObject<'j>> {
    let rows = env.new_object_array((values.len() / width) as i32, "[D", JObject::null())?;
    for (i, row) in values.chunks_exact(width).enumerate() {
        let data = env.auto_local(api::doubles(env, row)?);
        env.set_object_array_element(&rows, i as i32, &data)?;
    }
    Ok(env.new_object(
        "org/apache/commons/math3/linear/Array2DRowRealMatrix",
        "([[DZ)V",
        &[(&rows).into(), false.into()],
    )?)
}

#[cfg(feature = "htsjdk-jni")]
fn appendRows(env: &mut JNIEnv, matrix: &JObject, values: &mut Vec<f64>) -> HtsResult<()> {
    let height = env
        .call_method(matrix, "getRowDimension", "()I", &[])?
        .i()?;
    let width = env
        .call_method(matrix, "getColumnDimension", "()I", &[])?
        .i()? as usize;
    for i in 0..height {
        let row = env
            .call_method(matrix, "getRow", "(I)[D", &[i.into()])?
            .l()?;
        let row = env.auto_local(JDoubleArray::from(row));
        let offset = values.len();
        values.resize(offset + width, 0.);
        env.get_double_array_region(&row, 0, &mut values[offset..])?;
    }
    Ok(())
}

#[cfg(feature = "htsjdk-jni")]
fn calculateReducedObservationMatrix(
    env: &mut JNIEnv,
    data: &[f64],
    kernel: Kernel,
    dimension: usize,
) -> HtsResult<Matrix> {
    if dimension > data.len() {
        log(env,LOGGER,"warn",&format!("Specified dimension of the kernel approximation ({dimension}) exceeds the number of data points ({}) to segment; using all data points to calculate kernel matrix.",data.len()))?;
    }
    let p = dimension.min(data.len());
    log(
        env,
        LOGGER,
        "debug",
        &format!("Subsampling {p} points from data to find kernel approximation..."),
    )?;
    let seed = env.new_object("java/util/Random", "(J)V", &[RANDOM_SEED.into()])?;
    let rng = env
        .call_static_method(
            "org/apache/commons/math3/random/RandomGeneratorFactory",
            "createRandomGenerator",
            "(Ljava/util/Random;)Lorg/apache/commons/math3/random/RandomGenerator;",
            &[(&seed).into()],
        )?
        .l()?;
    let sample = if p == data.len() {
        data.to_vec()
    } else {
        let mut sample = Vec::with_capacity(p);
        for _ in 0..p {
            let i = env
                .call_method(&rng, "nextInt", "(I)I", &[(data.len() as i32).into()])?
                .i()?;
            sample.push(data[i as usize]);
        }
        sample
    };
    log(
        env,
        LOGGER,
        "debug",
        &format!("Calculating kernel matrix of subsampled data ({p} x {p})..."),
    )?;
    let mut symmetric = vec![0.; p * p];
    for i in 0..p {
        let row = kernel(env, &sample[i..i + 1], &sample[..=i])?;
        for (j, &value) in row.iter().enumerate() {
            symmetric[i * p + j] = value;
            symmetric[j * p + i] = value;
        }
    }
    log(
        env,
        LOGGER,
        "debug",
        &format!("Performing SVD of kernel matrix of subsampled data ({p} x {p})..."),
    )?;
    let subKernelMatrix = matrix(env, &symmetric, p)?;
    let svd = env.new_object(
        "org/apache/commons/math3/linear/SingularValueDecomposition",
        "(Lorg/apache/commons/math3/linear/RealMatrix;)V",
        &[(&subKernelMatrix).into()],
    )?;
    log(
        env,
        LOGGER,
        "debug",
        &format!(
            "Calculating reduced observation matrix ({} x {p})...",
            data.len()
        ),
    )?;
    let s = env
        .call_method(&svd, "getSingularValues", "()[D", &[])?
        .l()?;
    let invSqrtSingularValues = api::read_doubles(env, s)?
        .into_iter()
        .map(|v| 1.0 / (v.sqrt() + EPSILON))
        .collect::<Vec<_>>();
    let u = env
        .call_method(
            &svd,
            "getU",
            "()Lorg/apache/commons/math3/linear/RealMatrix;",
            &[],
        )?
        .l()?;
    let mut subKernelU = Vec::with_capacity(p * p);
    appendRows(env, &u, &mut subKernelU)?;
    for row in subKernelU.chunks_exact_mut(p) {
        for (v, scale) in row.iter_mut().zip(&invSqrtSingularValues) {
            *v *= scale;
        }
    }
    let subKernelU = matrix(env, &subKernelU, p)?;
    let mut values = Vec::with_capacity(data.len() * p);
    // Each output row has the same reduction order in Commons Math. Bound the Java
    // transport buffers independently of the number of loci on this contig.
    for rows in data.chunks(512) {
        env.with_local_frame(8, |env| -> HtsResult<()> {
            let block = kernel(env, rows, &sample)?;
            let block = matrix(env, &block, p)?;
            let product = env.call_method(
                &block, "multiply", "(Lorg/apache/commons/math3/linear/RealMatrix;)Lorg/apache/commons/math3/linear/RealMatrix;",
                &[(&subKernelU).into()])?.l()?;
            appendRows(env, &product, &mut values)?;
            Ok(())
        })?;
    }
    Ok(Matrix { values, columns: p })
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
#[derive(Default)]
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
fn calculateSegmentCost(
    start: usize,
    end: usize,
    z: &Matrix,
    diagonal: &[f64],
    cost: &mut Cost,
) -> f64 {
    let n = z.height();
    let row = z.row(start);
    cost.d = diagonal[start];
    cost.w.clear();
    cost.w.extend_from_slice(row);
    cost.v = api::stream_sum(row.iter().map(|w| w * w));
    // Traverse the same two ordered ranges as the Java recurrence. The
    // initial row is already included, also for a one-point segment.
    let stop = if start <= end { end + 1 } else { n };
    for i in start + 1..stop {
        cost.add(i, z, diagonal);
    }
    let mut len = stop - start;
    if start > end {
        for i in 0..=end {
            cost.add(i, z, diagonal);
        }
        len += end + 1;
    }
    cost.c = cost.d - cost.v / (len as f64);
    cost.c
}

#[derive(Default)]
struct WindowScratch {
    left: Cost,
    right: Cost,
    total: Cost,
    windowCosts: Vec<f64>,
}

fn calculateWindowCosts(
    z: &Matrix,
    diag: &[f64],
    windowSize: usize,
    scratch: &mut WindowScratch,
) {
    let n = z.height();
    let mut start = (n + 1 - windowSize) % n;
    let mut end = windowSize % n;
    let WindowScratch { left, right, total, windowCosts } = scratch;
    calculateSegmentCost(start, 0, z, diag, left);
    calculateSegmentCost(1, end, z, diag, right);
    calculateSegmentCost(start, end, z, diag, total);
    windowCosts.resize(n, 0.);
    windowCosts[0] = left.c + right.c - total.c;
    let reciprocal = 1. / (windowSize as f64);
    let advance = |i: usize| if i + 1 == n { 0 } else { i + 1 };
    // The final slide rewrites slot zero with its accumulated rounding.
    for center in 0..n {
        let next = advance(center);
        let endNext = advance(end);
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
        start = advance(start);
        end = endNext;
    }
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
    let mut scratch = WindowScratch::default();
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
        calculateWindowCosts(z, diagonal, w, &mut scratch);
        #[cfg(feature = "htsjdk-jni")]
        log(
            env,
            LOGGER,
            "debug",
            &format!("Finding local minima of local changepoint costs for window size {w}..."),
        )?;
        let minima = PersistenceOptimizer::new(&scratch.windowCosts)
            .map_err(|msg| Failure(3, msg.into()))?;
        // ArrayList.remove(Integer.valueOf(index)) removes only the first
        // occurrence of each endpoint, before truncation to the window limit.
        let mut first = Some(0);
        let mut last = Some(n - 1);
        candidates.extend(
            minima
                .getMinimaIndices()
                .iter()
                .copied()
                .filter(|&i| {
                    if first == Some(i) {
                        first = None;
                        false
                    } else if last == Some(i) {
                        last = None;
                        false
                    } else {
                        true
                    }
                })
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
    let logs = api::transform(
        env,
        "logarithms",
        &(0..=max)
            .map(|i| n as f64 / (i as f64 + EPSILON))
            .collect::<Vec<_>>(),
    )?;
    #[cfg(feature = "jvm-free")]
    let logs = (0..=max.min(candidates.len()))
        .map(|i| commons_math::special::natural_log(n as f64 / (i as f64 + EPSILON)));
    let penalties = logs
        .into_iter()
        .enumerate()
        .map(|(i, l)| linear * i as f64 + logLinear * i as f64 * l)
        .collect::<Vec<_>>();
    candidates.sort_unstable();
    candidates.dedup();
    let mut segments = Vec::with_capacity(candidates.len() + 1);
    // Only the scalar cost survives here. Each recomputation overwrites
    // every accumulator, including the entire first row of W.
    let mut scratch = Cost::default();
    let mut start = 0;
    for end in candidates.into_iter().chain(std::iter::once(n - 1)) {
        segments.push(Segment {
            start,
            end,
            cost: calculateSegmentCost(start, end, z, d, &mut scratch),
        });
        start = (end + 1).min(n - 1);
    }
    let mut totals = Vec::with_capacity(segments.len());
    totals.push(api::stream_sum(segments.iter().map(|s| s.cost)));
    let mut changes = Vec::with_capacity(segments.len() - 1);
    let mut pairCost = |left: &Segment, right: &Segment| {
        let merged = calculateSegmentCost(left.start, right.end, z, d, &mut scratch);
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
    let z = calculateReducedObservationMatrix(env, data, kernel, dimension)?;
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
