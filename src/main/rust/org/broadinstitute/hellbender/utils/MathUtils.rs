//! Scalar and array utilities from GATK MathUtils.

use crate::failure::{Failure, HtsResult};

/// MathUtils.sum(int[]) accumulates in a Java long before its caller narrows the result.
pub fn sum_ints(values: &[i32]) -> i64 {
    values.iter().map(|&value| i64::from(value)).sum()
}

/// The original stream squares and sums as int before widening the result.
#[allow(non_snake_case)]
pub fn sumOfSquares(values: &[i32]) -> f64 {
    let sum = values.iter().fold(0i32, |acc, &x| acc.wrapping_add(x.wrapping_mul(x)));
    f64::from(sum)
}

/// The public overload uses Utils' shared Commons Math permutation stream.
#[allow(non_snake_case)]
pub fn sampleIndicesWithoutReplacement(n: i32, k: i32) -> crate::failure::HtsResult<Vec<i32>> {
    crate::utils::getRandomDataGenerator().nextPermutation(n, k)
}

/// LOG10_E is initialized by the pinned release from Math.log10(Math.E).
#[allow(non_snake_case)]
pub(crate) fn logToLog10(ln: f64, log10_e: f64) -> f64 {
    ln * log10_e
}

/// The double-array overload adds in encounter order, starting at positive zero.
pub(crate) fn sum(values: &[f64]) -> f64 {
    values.iter().fold(0.0, |sum, value| sum + value)
}

#[allow(non_snake_case)]
pub(crate) fn binarySearchFindZero(
    f: impl Fn(f64) -> f64,
    mut bottom: f64,
    mut top: f64,
    precision: f64,
) -> Option<f64> {
    let signum = |v: f64| {
        if v == 0.0 || v.is_nan() {
            v
        } else {
            1.0f64.copysign(v)
        }
    };
    while top - bottom > precision {
        let mid = (bottom + top) / 2.0;
        let lo = f(bottom);
        let hi = f(top);
        let middle = f(mid);
        if signum(lo) == signum(hi) {
            return None;
        }
        if signum(lo) == signum(middle) {
            bottom = mid;
        } else {
            top = mid;
        }
    }
    Some((bottom + top) / 2.0)
}

/// MathUtils.median(int[]). The default Commons Math percentile at 50%
/// selects the middle element or interpolates halfway between the middle
/// pair. The empty input produces NaN, which FastMath.round maps to zero.
/// Preserve the source order by selecting only on a private copy.
pub fn median(values: &[i32]) -> i32 {
    match values {
        [] => 0,
        [only] => *only,
        _ if values.len() <= 16 => {
            let mut inline = [0; 16];
            let scratch = &mut inline[..values.len()];
            scratch.copy_from_slice(values);
            crate::math_utils_native::roundedIntegerMedian(scratch)
        }
        _ => crate::math_utils_native::roundedIntegerMedian(&mut values.to_vec()),
    }
}

/// Nullable boundary for the Utils.nonNull check in median(int[]).
#[allow(non_snake_case)]
pub fn medianNullable(values: Option<&[i32]>) -> HtsResult<i32> {
    values.map(median).ok_or_else(|| {
        Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into())
    })
}

/// Convert Java ints to exact doubles in input order for callers that
/// supply an existing output buffer.
pub fn median_values(values: &[i32], doubles: &mut [f64]) {
    for (double, value) in doubles.iter_mut().zip(values) {
        *double = f64::from(*value);
    }
}

#[allow(non_snake_case)]
pub(crate) fn fastRound(d: f64) -> i32 {
    if d > 0.0 {
        (d + 0.5) as i32
    } else {
        (d - 0.5) as i32
    }
}

#[allow(non_snake_case)]
pub fn isValidLog10Probability(result: f64) -> bool {
    result <= 0.0
}

/// The first maximum wins, including equal values and an initial NaN.
#[allow(non_snake_case)]
pub fn maxElementIndex(array: &[f64]) -> crate::failure::HtsResult<usize> {
    if array.is_empty() {
        return Err(crate::failure::Failure(
            3, "java.lang.IllegalArgumentException: array may not be empty".into(),
        ));
    }
    let mut maxI = 0;
    for i in 1..array.len() {
        if array[i] > array[maxI] {
            maxI = i;
        }
    }
    Ok(maxI)
}

fn array_at<T: Copy>(array: &[T], index: i32) -> HtsResult<T> {
    array.get(index as usize).copied().ok_or_else(|| {
        Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
            array.len()
        ))
    })
}

/// Java validates the array and the order of the bounds, then checks indices
/// only on actual array access. A zero-length range can return its start.
#[allow(non_snake_case)]
pub fn maxElementIndexRange(array: &[f64], start: i32, endIndex: i32) -> HtsResult<i32> {
    if array.is_empty() {
        return Err(Failure(3, "java.lang.IllegalArgumentException: array may not be empty".into()));
    }
    if start > endIndex {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Start cannot be after end.".into()));
    }
    let mut maxI = start;
    for i in start.wrapping_add(1)..endIndex {
        // Keep the left-to-right order of array reads, even for invalid bounds.
        if array_at(array, i)? > array_at(array, maxI)? {
            maxI = i;
        }
    }
    Ok(maxI)
}

#[allow(non_snake_case)]
pub fn maxElementIndexTo(array: &[f64], endIndex: i32) -> HtsResult<i32> {
    maxElementIndexRange(array, 0, endIndex)
}

/// MathUtils.maxElementIndex(int[]). Ties retain the first index.
#[allow(non_snake_case)]
pub fn maxElementIndexInt(array: &[i32]) -> usize {
    let mut maxIndex = 0;
    let mut currentMax = i32::MIN;
    for (i, &value) in array.iter().enumerate() {
        if value > currentMax {
            maxIndex = i;
            currentMax = value;
        }
    }
    maxIndex
}

#[allow(non_snake_case)]
pub fn arrayMaxInt(array: &[i32]) -> HtsResult<i32> {
    array_at(array, maxElementIndexInt(array) as i32)
}

#[allow(non_snake_case)]
pub fn arrayMaxRange(array: &[i32], from: i32, to: i32, defaultValue: i32) -> HtsResult<i32> {
    if to <= from {
        if from < 0 {
            // Explicit ArrayIndexOutOfBoundsException(int), unlike a VM bounds check.
            return Err(Failure(3, format!(
                "java.lang.ArrayIndexOutOfBoundsException: Array index out of range: {from}"
            )));
        }
        return Ok(defaultValue);
    }
    let mut value = array_at(array, from)?;
    for i in from + 1..to {
        value = value.max(array_at(array, i)?);
    }
    Ok(value)
}

#[allow(non_snake_case)]
pub fn arrayMax(array: &[f64]) -> HtsResult<f64> {
    Ok(array[maxElementIndex(array)?])
}

#[allow(non_snake_case)]
pub fn arrayMin(array: &[i32]) -> HtsResult<i32> {
    let first = array_at(array, 0)?;
    Ok(array[1..].iter().copied().fold(first, i32::min))
}

#[allow(non_snake_case)]
pub fn minElementIndex(array: &[i32]) -> HtsResult<usize> {
    array.iter().enumerate().min_by_key(|&(_, value)| *value)
        .map(|(index, _)| index)
        .ok_or_else(|| Failure(3, "java.lang.IllegalArgumentException: array may not be empty".into()))
}

#[allow(non_snake_case)]
pub fn toIntExactOrThrow<E>(toConvert: i64, exceptionSupplier: impl FnOnce() -> E) -> Result<i32, E> {
    i32::try_from(toConvert).map_err(|_| exceptionSupplier())
}

#[derive(Clone, Default)]
pub struct RunningAverage {
    mean: f64,
    s: f64,
    obs_count: i64,
}

#[allow(non_snake_case)]
impl RunningAverage {
    pub fn add(&mut self, obs: f64) {
        self.obs_count = self.obs_count.wrapping_add(1);
        let old = self.mean;
        self.mean += (obs - self.mean) / self.obs_count as f64;
        self.s += (obs - old) * (obs - self.mean);
    }
    pub fn addAll(&mut self, observations: impl IntoIterator<Item = f64>) {
        for obs in observations {
            self.add(obs);
        }
    }
    pub fn mean(&self) -> f64 {
        self.mean
    }
    pub fn observationCount(&self) -> i64 {
        self.obs_count
    }
    pub fn var(&self) -> f64 {
        self.s / self.obs_count.wrapping_sub(1) as f64
    }
    pub fn stddev(&self) -> f64 {
        self.var().sqrt()
    }
    pub fn merge(&mut self, other: &Self) {
        let count = self.obs_count.wrapping_add(other.obs_count);
        if self.obs_count > 0 || other.obs_count > 0 {
            self.mean = (self.mean * self.obs_count as f64 + other.mean * other.obs_count as f64)
                / count as f64;
            // The original adds the two accumulated sums without a correction
            // for the difference between their means.
            self.s += other.s;
        }
        self.obs_count = count;
    }
}

#[allow(non_snake_case)]
pub fn fastBernoulliEntropy(p: f64) -> f64 {
    let product = p * (1.0 - p);
    product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product)
}
