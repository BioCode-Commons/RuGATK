//! Normalization of the strand contingency table before Fisher's exact test.
#![allow(non_snake_case)]

const TARGET_TABLE_SIZE: f64 = 200.0;

/// The first overflowing addition throws, even when a later count would cancel it.
pub fn addExact(first: i32, rest: &[i32]) -> Result<i32, (i32, i32)> {
    rest.iter().try_fold(first, |sum, &count| {
        sum.checked_add(count).ok_or((sum, count))
    })
}

/// Zero keeps the identical array. A negative result requests the original JDK
/// ArithmeticException using the captured counts at the upstream source lines.
pub fn normFactor(counts: [i32; 4]) -> f64 {
    match addExact(counts[0], &counts[1..]) {
        Err(_) => -1.0,
        Ok(sum) if f64::from(sum) <= TARGET_TABLE_SIZE * 2.0 => 0.0,
        Ok(sum) => f64::from(sum) / TARGET_TABLE_SIZE,
    }
}

pub fn normalizeContingencyTable(row: [i32; 2], norm_factor: f64) -> [i32; 2] {
    row.map(|count| (f64::from(count) / norm_factor) as i32)
}
