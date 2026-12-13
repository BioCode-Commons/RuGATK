//! Port of the fdlibm operations used by OpenJDK 17's StrictMath.log10.
//! Based on https://netlib.org/fdlibm/e_log10.c and https://netlib.org/fdlibm/e_log.c.
//!
//! Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//! Developed at SunSoft, a Sun Microsystems, Inc. business.
//! Permission to use, copy, modify, and distribute this software is freely
//! granted, provided that this notice is preserved.

const LN2_HIGH: f64 = f64::from_bits(0x3fe62e42fee00000);
const LN2_LOW: f64 = f64::from_bits(0x3dea39ef35793c76);
const LG1: f64 = f64::from_bits(0x3fe5555555555593);
const LG2: f64 = f64::from_bits(0x3fd999999997fa04);
const LG3: f64 = f64::from_bits(0x3fd2492494229359);
const LG4: f64 = f64::from_bits(0x3fcc71c51d8e78af);
const LG5: f64 = f64::from_bits(0x3fc7466496cb03de);
const LG6: f64 = f64::from_bits(0x3fc39a09d078c69f);
const LG7: f64 = f64::from_bits(0x3fc2f112df3e5244);
const FRACTION: u64 = (1 << 52) - 1;

/// Natural logarithm for the mantissa from the outer base-ten reduction.
fn log_mantissa(x: f64) -> f64 {
    let bits = x.to_bits();
    let fraction_high = ((bits & FRACTION) >> 32) as u32;
    let scale = ((fraction_high + 0x95f64) >> 20) as i32;
    let exponent = (bits >> 52) as i32 - 1023 + scale;
    let f = f64::from_bits((bits & FRACTION) | (((1023 - scale) as u64) << 52)) - 1.0;
    let k = f64::from(exponent);
    // Keep the original order of the compensated sums in each range.
    if ((fraction_high + 2) & 0x000fffff) < 3 {
        if f == 0.0 {
            return k * LN2_HIGH + k * LN2_LOW;
        }
        let r = f * f * (0.5 - (1.0 / 3.0) * f);
        return if exponent == 0 {
            f - r
        } else {
            k * LN2_HIGH - ((r - k * LN2_LOW) - f)
        };
    }

    let s = f / (2.0 + f);
    let z = s * s;
    let w = z * z;
    let even = w * (LG2 + w * (LG4 + w * LG6));
    let odd = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    let r = odd + even;
    if (0x6147a..=0x6b851).contains(&fraction_high) {
        let half_square = 0.5 * f * f;
        let inner = s * (half_square + r);
        if exponent == 0 {
            f - (half_square - inner)
        } else {
            k * LN2_HIGH - ((half_square - (inner + k * LN2_LOW)) - f)
        }
    } else if exponent == 0 {
        f - s * (f - r)
    } else {
        k * LN2_HIGH - ((s * (f - r) - k * LN2_LOW) - f)
    }
}

pub(super) fn log10(mut x: f64) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x < 0.0 {
        return f64::NAN;
    }
    if !x.is_finite() {
        return x;
    }

    let mut adjustment = 0;
    if x.is_subnormal() {
        x *= (1_u64 << 54) as f64;
        adjustment = -54;
    }
    let bits = x.to_bits();
    let exponent = (bits >> 52) as i32 - 1023 + adjustment;
    let correction = i32::from(exponent < 0);
    let mantissa = f64::from_bits((bits & FRACTION) | (((1023 - correction) as u64) << 52));
    let power = f64::from(exponent + correction);
    let log10_2_high = f64::from_bits(0x3fd34413509f6000);
    let log10_2_low = f64::from_bits(0x3d59fef311f12b36);
    let inv_ln10 = f64::from_bits(0x3fdbcb7b1526e50e);
    let low = power * log10_2_low + inv_ln10 * log_mantissa(mantissa);
    low + power * log10_2_high
}
