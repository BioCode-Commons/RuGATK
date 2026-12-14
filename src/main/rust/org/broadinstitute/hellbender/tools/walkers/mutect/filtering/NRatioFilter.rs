//! Per-site ratio of N bases to alternate-allele depth in FilterMutectCalls.
#![allow(non_snake_case)]

/// MathUtils.sum(int[]) uses a long. GATK narrows that sum before subtracting
/// the reference depth, so subtraction must retain Java's 32-bit wraparound.
pub fn alternateDepth(sumOfDepths: i64, referenceDepth: i32) -> i32 {
    (sumOfDepths as i32).wrapping_sub(referenceDepth)
}

/// Called after the zero-depth short circuit, which avoids looking up NCount.
pub fn isArtifact(nCount: i32, altCount: i32, maxNRatio: f64) -> bool {
    f64::from(nCount) / f64::from(altCount) >= maxNRatio
}
