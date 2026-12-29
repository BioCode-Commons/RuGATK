//! Mann–Whitney statistics for GATK 4.7.0.0 read rank-sum annotations.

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

// Each series has at most nine observations. Enumerate each distinct grouping
// exactly once, retaining the release's FastMath and HTSJDK bin semantics.

/// One-sided rank statistics consumed by the read rank-sum annotations.
/// The normal approximation only needs Z. The exact branch also needs P
/// because it obtains Z from the standard normal quantile.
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
