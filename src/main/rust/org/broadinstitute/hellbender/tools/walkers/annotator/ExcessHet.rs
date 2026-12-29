//! GATK germline ExcessHet without JNI. Counts use the default founder set.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    genotype_counts::GenotypeCounts,
    math_utils_native::Log10Math,
};

const MIN_NEEDED_VALUE: f64 = 1.0e-16;

pub fn exactTest(hetCount: i32, refCount: i32, homCount: i32) -> HtsResult<f64> {
    for (n, label) in [(hetCount, "Het"), (refCount, "Ref"), (homCount, "Hom")] {
        if n < 0 {
            return Err(Failure(
                3,
                format!("java.lang.IllegalArgumentException: {label} count cannot be less than 0"),
            ));
        }
    }
    let rareCopies = refCount
        .min(homCount)
        .wrapping_mul(2)
        .wrapping_add(hetCount);
    let n = hetCount.wrapping_add(refCount).wrapping_add(homCount);
    let length = rareCopies.wrapping_add(1);
    if length < 0 {
        return Err(Failure(
            3,
            format!("java.lang.NegativeArraySizeException: {length}"),
        ));
    }
    let bounds = |i| {
        Failure(
            3,
            format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {length}"
    ),
        )
    };
    if rareCopies == 0 && hetCount == 0 {
        return Ok(1.0);
    }
    let twice = 2.0 * f64::from(n);
    let rare = f64::from(rareCopies);
    let mut mid = (rare * (twice - rare) / (twice - 1.0)).floor() as i32;
    if mid % 2 != rareCopies % 2 {
        mid = mid.wrapping_add(1);
    }
    if !(0..length).contains(&mid) {
        return Err(bounds(mid));
    }
    // The small cohort case needs no heap allocation.
    let mut stack = [0.0; 32];
    let mut heap;
    let probs = if length as usize <= stack.len() {
        &mut stack[..length as usize]
    } else {
        heap = vec![0.0; length as usize];
        &mut heap[..]
    };
    probs[mid as usize] = 1.0;
    let mut mysum = 1.0;
    let mut h = mid;
    let mut r = (rareCopies - mid) / 2;
    let mut c = n.wrapping_sub(h).wrapping_sub(r);
    while h >= 2 {
        let p = probs[h as usize] * f64::from(h) * (f64::from(h) - 1.0)
            / (4.0 * (f64::from(r) + 1.0) * (f64::from(c) + 1.0));
        if p < MIN_NEEDED_VALUE {
            break;
        }
        h -= 2;
        probs[h as usize] = p;
        mysum += p;
        r = r.wrapping_add(1);
        c = c.wrapping_add(1);
    }
    h = mid;
    r = (rareCopies - mid) / 2;
    c = n.wrapping_sub(h).wrapping_sub(r);
    while h <= rareCopies - 2 {
        let p = probs[h as usize] * 4.0 * f64::from(r) * f64::from(c)
            / ((f64::from(h) + 2.0) * (f64::from(h) + 1.0));
        if p < MIN_NEEDED_VALUE {
            break;
        }
        h += 2;
        probs[h as usize] = p;
        mysum += p;
        r = r.wrapping_sub(1);
        c = c.wrapping_sub(1);
    }
    let index = hetCount as usize;
    let mut right = *probs.get(index).ok_or_else(|| bounds(hetCount))? / mysum;
    if hetCount != rareCopies {
        // Preserve StatUtils.sum order and the two distinct divisions.
        let suffix = probs[index + 1..].iter().fold(0.0, |sum, p| sum + p);
        right += suffix / mysum;
    }
    Ok(right.clamp(0.0, 1.0))
}

pub fn calculateEH(
    counts: GenotypeCounts,
    sampleCount: i32,
    math: &Log10Math,
) -> HtsResult<(i32, f64)> {
    let p = exactTest(
        counts.getHets() as i32,
        counts.getRefs() as i32,
        counts.getHoms() as i32,
    )?;
    let score = if p < 1.0e-59 {
        -10.0 * (math.log10)(MIN_NEEDED_VALUE)
    } else {
        -10.0 * (math.log10)(p) + 0.0
    };
    Ok((sampleCount, score))
}
