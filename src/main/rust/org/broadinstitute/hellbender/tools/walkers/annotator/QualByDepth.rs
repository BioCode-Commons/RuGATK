//! Quality normalized by the depth of variant genotypes, as in GATK 4.7.0.0.
#![allow(non_snake_case)]

const MAX_QD_BEFORE_FIXING: f64 = 35.0;
const IDEAL_HIGH_QD: f64 = 30.0;
const JITTER_SIGMA: f64 = 3.0;

pub fn getKeyNames() -> &'static str {
    "QD"
}

/// The adapter evaluates virtual methods only on their original branch. The
/// installer lowers these predicates on JVM booleans at the named call sites.
pub struct Guards;
impl Guards {
    pub fn has_quality(has_log10_or_approx: bool) -> bool {
        has_log10_or_approx
    }
    pub fn has_genotypes(is_empty: bool) -> bool {
        !is_empty
    }
    pub fn read_raw_qual(has_log10: bool) -> bool {
        !has_log10
    }
    pub fn variant_genotype(is_het_or_homvar: bool) -> bool {
        is_het_or_homvar
    }
    pub fn no_ad(has_ad: bool) -> bool {
        !has_ad
    }
    pub fn no_dp(has_dp: bool) -> bool {
        !has_dp
    }
}

pub fn phred_qual(log10_error: f64) -> f64 {
    -10.0 * log10_error
}
pub fn annotate(qual: f64, depth: i32) -> f64 {
    qual / f64::from(depth)
}

/// `None` requests one nextGaussian() on Utils.getRandomGenerator(). NaN
/// takes that path as in Java. The ordinary branch preserves negative zero.
pub fn fixTooHighQD(qd: f64) -> Option<f64> {
    if qd < MAX_QD_BEFORE_FIXING {
        Some(qd)
    } else {
        None
    }
}

pub fn fix_with_gaussian(gaussian: f64) -> f64 {
    IDEAL_HIGH_QD + gaussian * JITTER_SIGMA
}

#[derive(Clone, Copy)]
pub struct Depth {
    pub total: i32,
    pub ad_restricted: i32,
}

impl Depth {
    /// MathUtils.sum returns a long. GATK narrows it to int before entering
    /// this branch and uses Java int arithmetic for both accumulators.
    pub fn with_ad(self, total_ad: i32, ref_ad: i32) -> Self {
        Self {
            total: self.total.wrapping_add(total_ad),
            ad_restricted: if total_ad.wrapping_sub(ref_ad) > 1 {
                self.ad_restricted.wrapping_add(total_ad)
            } else {
                self.ad_restricted
            },
        }
    }

    pub fn with_fallback(total: i32, evidence_or_dp: i32) -> i32 {
        total.wrapping_add(evidence_or_dp)
    }

    pub fn getDepth(self) -> i32 {
        if self.ad_restricted > 0 {
            self.ad_restricted
        } else {
            self.total
        }
    }
}
