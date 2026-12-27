//! Mann–Whitney statistics for GATK 4.7.0.0 read rank-sum annotations.
#![allow(non_snake_case)]

#[cfg(feature = "htsjdk-jni")]
use jni::{errors::Result, objects::JObject, JNIEnv};

#[cfg(feature = "htsjdk-jni")]
const TEST_TYPE: &str = "org/broadinstitute/hellbender/utils/MannWhitneyU$TestType";
#[cfg(feature = "htsjdk-jni")]
const TEST_TYPE_SIGNATURE: &str = "Lorg/broadinstitute/hellbender/utils/MannWhitneyU$TestType;";

#[cfg(feature = "htsjdk-jni")]
fn is_side(env: &mut JNIEnv, side: &JObject, name: &str) -> Result<bool> {
    let constant = env
        .get_static_field(TEST_TYPE, name, TEST_TYPE_SIGNATURE)?
        .l()?;
    env.is_same_object(side, &constant)
}

#[cfg(feature = "htsjdk-jni")]
pub fn calculateZ(
    env: &mut JNIEnv,
    u: f64,
    n1: i32,
    n2: i32,
    nties: f64,
    side: &JObject,
) -> Result<f64> {
    let product = f64::from(n1.wrapping_mul(n2));
    let m = product / 2.0;
    let correction = if is_side(env, side, "TWO_SIDED")? {
        if u - m >= 0.0 {
            0.5
        } else {
            -0.5
        }
    } else if is_side(env, side, "FIRST_DOMINATES")? {
        -0.5
    } else {
        0.5
    };
    z_score(env, u, n1, n2, nties, correction)
}

#[cfg(feature = "htsjdk-jni")]
fn z_score(
    env: &mut JNIEnv,
    u: f64,
    n1: i32,
    n2: i32,
    nties: f64,
    mut correction: f64,
) -> Result<f64> {
    let product = f64::from(n1.wrapping_mul(n2));
    let m = product / 2.0;
    if nties == 0.0 {
        correction = 0.0;
    }
    let n = n1.wrapping_add(n2);
    let divisor = n.wrapping_mul(n.wrapping_sub(1));
    let variance = (product / 12.0) * (f64::from(n.wrapping_add(1)) - nties / f64::from(divisor));
    let sigma = env
        .call_static_method("java/lang/Math", "sqrt", "(D)D", &[variance.into()])?
        .d()?;
    Ok((u - m - correction) / sigma)
}

#[cfg(feature = "htsjdk-jni")]
pub struct TestResult {
    pub u: f64,
    pub z: f64,
    pub p: f64,
    pub medianShift: f64,
}

struct Rank {
    value: f64,
    rank: f32,
    first: bool,
}

// Java sorts both input arrays in place, then merges, taking the first series on ties.
fn calculateRank(a: &mut [f64], b: &mut [f64]) -> (Vec<Rank>, Vec<usize>) {
    fn compare(a: &f64, b: &f64) -> std::cmp::Ordering {
        match (a.is_nan(), b.is_nan()) {
            (false, false) => a.total_cmp(b),
            (x, y) => x.cmp(&y),
        }
    }
    a.sort_by(compare);
    b.sort_by(compare);
    let mut ranks = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i + j < a.len() + b.len() {
        let first = j == b.len() || (i < a.len() && a[i] <= b[j]);
        let value = if first {
            i += 1;
            a[i - 1]
        } else {
            j += 1;
            b[j - 1]
        };
        ranks.push(Rank {
            value,
            first,
            rank: (i + j) as f32,
        });
    }
    let mut ties = vec![];
    let mut start = 0;
    while start < ranks.len() {
        let mut end = start + 1;
        let mut sum = ranks[start].rank;
        while end < ranks.len() && ranks[end].value == ranks[start].value {
            sum += ranks[end].rank;
            end += 1;
        }
        if end - start > 1 {
            ties.push(end - start);
            let average = sum / (end - start) as f32;
            for item in &mut ranks[start..end] {
                item.rank = average;
            }
        }
        start = end;
    }
    (ranks, ties)
}

#[cfg(feature = "htsjdk-jni")]
fn transformTies(env: &mut JNIEnv, n: usize, ties: &[usize]) -> Result<f64> {
    let mut sum = 0.0;
    for &count in ties {
        if count != n {
            let x = count as f64;
            sum += env
                .call_static_method("java/lang/Math", "pow", "(DD)D", &[x.into(), 3.0.into()])?
                .d()?
                - x;
        }
    }
    Ok(sum)
}

// Each series has at most nine observations. Enumerate each distinct grouping
// exactly once, retaining the release's FastMath and HTSJDK bin semantics.
#[cfg(feature = "htsjdk-jni")]
fn permutationTest(env: &mut JNIEnv, ranks: &[Rank], n: usize, u: f64) -> Result<f64> {
    fn bin<'j>(env: &mut JNIEnv<'j>, u: f64) -> Result<JObject<'j>> {
        let key = env
            .call_static_method(
                "org/apache/commons/math3/util/FastMath",
                "round",
                "(D)J",
                &[(2.0 * u).into()],
            )?
            .j()?;
        env.call_static_method(
            "java/lang/Long",
            "valueOf",
            "(J)Ljava/lang/Long;",
            &[key.into()],
        )?
        .l()
    }
    env.with_local_frame(192, |env| {
        let hist = env.new_object("htsjdk/samtools/util/Histogram", "()V", &[])?;
        let mut groups = vec![1u8; ranks.len()];
        groups[..n].fill(0);
        let permutations = env
            .call_static_method(
                "org/apache/commons/math3/util/CombinatoricsUtils",
                "binomialCoefficient",
                "(II)J",
                &[
                    (ranks.len() as i32).into(),
                    ((ranks.len() - n) as i32).into(),
                ],
            )?
            .j()?;
        // With both series shorter than ten, U is an exact half-integer
        // between zero and n1*n2. Keep each immutable boxed key local to
        // this histogram. At most 2*9*9+1 keys are live within the frame.
        let mut keys: Vec<Option<JObject>> =
            (0..=2 * n * (ranks.len() - n)).map(|_| None).collect();
        let mut first = vec![0.0; n];
        for index in 0..permutations {
            for (slot, rank) in first
                .iter_mut()
                .zip(ranks.iter().zip(&groups).filter(|(_, g)| **g == 0))
            {
                *slot = f64::from(rank.0.rank);
            }
            let other = crate::math_utils::sum(&first) - (n * (n + 1)) as f64 / 2.0;
            let slot = &mut keys[(2.0 * other) as usize];
            let key = match slot {
                Some(k) => k,
                None => slot.insert(bin(env, other)?),
            };
            crate::instance_method::invoke!(
                env,
                &hist,
                "increment",
                "(Ljava/lang/Comparable;)V",
                &[(&*key).into()]
            )?;
            if index + 1 < permutations {
                let k = groups.windows(2).rposition(|p| p[0] < p[1]).unwrap();
                let last = groups.iter().rposition(|&x| x > groups[k]).unwrap();
                groups.swap(k, last);
                groups[k + 1..].reverse();
            }
        }
        let key = bin(env, u)?;
        let at = env
            .call_method(
                &hist,
                "get",
                "(Ljava/lang/Comparable;)Lhtsjdk/samtools/util/Histogram$Bin;",
                &[(&key).into()],
            )?
            .l()?;
        let mut count = env.call_method(&at, "getValue", "()D", &[])?.d()? / 2.0;
        let values = env
            .call_method(&hist, "values", "()Ljava/util/Collection;", &[])?
            .l()?;
        let it = env
            .call_method(&values, "iterator", "()Ljava/util/Iterator;", &[])?
            .l()?;
        while env.call_method(&it, "hasNext", "()Z", &[])?.z()? {
            let item = env
                .call_method(&it, "next", "()Ljava/lang/Object;", &[])?
                .l()?;
            let item = env.auto_local(item);
            let id = env
                .call_method(&*item, "getId", "()Ljava/lang/Comparable;", &[])?
                .l()?;
            let id = env.auto_local(id);
            if env
                .call_method(&*id, "compareTo", "(Ljava/lang/Long;)I", &[(&key).into()])?
                .i()?
                < 0
            {
                count += env.call_method(&*item, "getValue", "()D", &[])?.d()?;
            }
        }
        Ok(count / env.call_method(&hist, "getCount", "()D", &[])?.d()?)
    })
}

#[cfg(feature = "htsjdk-jni")]
fn median(sorted: &[f64]) -> f64 {
    let mid = sorted.len() / 2;
    if sorted.len() & 1 == 0 {
        (sorted[mid] + sorted[mid - 1]) / 2.0
    } else {
        sorted[mid]
    }
}

/// Keep the Commons Math distribution with the annotator, scoped to its JVM.
#[cfg(feature = "htsjdk-jni")]
pub struct MannWhitneyU {
    normal: jni::objects::GlobalRef,
}

#[cfg(feature = "htsjdk-jni")]
impl MannWhitneyU {
    pub fn new(env: &mut JNIEnv) -> Result<Self> {
        let normal = env.new_object(
            "org/apache/commons/math3/distribution/NormalDistribution",
            "(DD)V",
            &[0.0.into(), 1.0.into()],
        )?;
        let normal = env.auto_local(normal);
        Ok(Self {
            normal: env.new_global_ref(&*normal)?,
        })
    }

    /// The FIRST_DOMINATES overload used by RankSumTest. The JVM overlay above
    /// retains its original signature for callers that supply a Java TestType.
    pub fn testFirstDominates(
        &self,
        env: &mut JNIEnv,
        a: &mut [f64],
        b: &mut [f64],
    ) -> Result<TestResult> {
        if a.is_empty() || b.is_empty() {
            return Ok(TestResult {
                u: f64::NAN,
                z: f64::NAN,
                p: f64::NAN,
                medianShift: f64::NAN,
            });
        }
        let (ranks, ties) = calculateRank(a, b);
        let nties = transformTies(env, ranks.len(), &ties)?;
        let sum = ranks
            .iter()
            .filter(|r| r.first)
            .fold(0f32, |s, r| s + r.rank);
        let n = a.len() as f64;
        let u = f64::from(sum) - n * (n + 1.0) / 2.0;
        let normal = self.normal.as_obj();
        let (z, p) = if a.len() >= 10 || b.len() >= 10 {
            let z = z_score(env, u, a.len() as i32, b.len() as i32, nties, -0.5)?;
            let p = 2.0
                * env
                    .call_method(normal, "cumulativeProbability", "(D)D", &[(0.0 + z).into()])?
                    .d()?;
            (z, p / 2.0)
        } else {
            let p = permutationTest(env, &ranks, a.len(), u)?;
            let z = env
                .call_method(normal, "inverseCumulativeProbability", "(D)D", &[p.into()])?
                .d()?;
            (z, p)
        };
        Ok(TestResult {
            u,
            z,
            p,
            medianShift: (median(a) - median(b)).abs(),
        })
    }
}

/// One-sided rank statistics consumed by the read rank-sum annotations.
/// The normal approximation only needs Z. The exact branch also needs P
/// because it obtains Z from the standard normal quantile.
#[cfg(feature = "jvm-free")]
pub mod native {
    use super::{calculateRank, Rank};
    use commons_math::{combinatorics::binomial_coefficient, distribution::NormalDistribution};

    const MINIMUM_NORMAL_N: usize = 10;

    pub struct FirstDominates {
        pub u: f64,
        pub z: f64,
        pub ties: f64,
        pub permutationProbability: Option<f64>,
    }

    fn transformTies(n: usize, ties: &[usize]) -> f64 {
        let mut sum = 0.0;
        for &count in ties {
            if count != n {
                // Whole-number tie bands. Preserve the conversion to double
                // before subtracting count and accumulating bands in order.
                let x = count as u128;
                sum += (x * x * x) as f64 - count as f64;
            }
        }
        sum
    }

    fn calculateZ(u: f64, n1: i32, n2: i32, ties: f64) -> f64 {
        let product = f64::from(n1.wrapping_mul(n2));
        let correction = if ties == 0.0 { 0.0 } else { -0.5 };
        let n = n1.wrapping_add(n2);
        let divisor = n.wrapping_mul(n.wrapping_sub(1));
        let variance =
            (product / 12.0) * (f64::from(n.wrapping_add(1)) - ties / f64::from(divisor));
        (u - product / 2.0 - correction) / variance.sqrt()
    }

    fn permutationTest(ranks: &[Rank], n1: usize, u: f64) -> f64 {
        // Both groups have 1..=9 entries. All ranks are exact half-integers.
        // At most C(18,9) = 48620 groupings contribute to the histogram.
        // Count the same groupings by adding each rank once, including every
        // choice of tied observations. Subtracting n1*(n1+1) from every bin
        // would only translate the histogram, so translate the cutoff instead.
        const LIMIT: usize = MINIMUM_NORMAL_N - 1;
        const MAX_SUM: usize = (2 * LIMIT) * (2 * LIMIT + 1);
        let mut ways = [[0u32; MAX_SUM + 1]; LIMIT + 1];
        ways[0][0] = 1;
        let cutoff = (2.0 * u) as usize + n1 * (n1 + 1);
        let mut upper = 0;
        for (i, rank) in ranks.iter().enumerate() {
            let x = (2.0 * rank.rank) as usize;
            upper = cutoff.min(upper + x);
            for j in (1..=n1.min(i + 1)).rev() {
                for sum in x..=upper {
                    ways[j][sum] += ways[j - 1][sum - x];
                }
            }
        }
        let less: u32 = ways[n1][..cutoff].iter().sum();
        let mid = f64::from(ways[n1][cutoff]) / 2.0 + f64::from(less);
        let count = binomial_coefficient(ranks.len() as i32, n1 as i32)
            .expect("both group sizes are between one and nine");
        mid / count as f64
    }

    /// Sort the two series in place, first series taking precedence on ties.
    /// As in Java the rank sums use float precision before calculating U.
    pub fn testFirstDominates(a: &mut [f64], b: &mut [f64]) -> FirstDominates {
        if a.is_empty() || b.is_empty() {
            return FirstDominates {
                u: f64::NAN,
                z: f64::NAN,
                ties: f64::NAN,
                permutationProbability: None,
            };
        }
        let (ranks, bands) = calculateRank(a, b);
        let ties = transformTies(ranks.len(), &bands);
        let sum = ranks
            .iter()
            .filter(|r| r.first)
            .fold(0f32, |s, r| s + r.rank);
        let n = a.len() as f64;
        let u = f64::from(sum) - n * (n + 1.0) / 2.0;
        let (z, permutationProbability) =
            if a.len() >= MINIMUM_NORMAL_N || b.len() >= MINIMUM_NORMAL_N {
                (calculateZ(u, a.len() as i32, b.len() as i32, ties), None)
            } else {
                let p = permutationTest(&ranks, a.len(), u);
                let z = NormalDistribution::standard()
                    .inverse_cumulative_probability(p)
                    .expect("a mid-bin probability lies within [0, 1]");
                (z, Some(p))
            };
        FirstDominates {
            u,
            z,
            ties,
            permutationProbability,
        }
    }
}
