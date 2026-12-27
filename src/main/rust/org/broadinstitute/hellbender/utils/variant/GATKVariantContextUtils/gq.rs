#![allow(non_snake_case)]

/// The GQ is the difference of the two smallest values, including ties.
pub fn calculateGQFromPLs(plValues: &[i32]) -> crate::failure::HtsResult<i32> {
    if plValues.len() < 2 {
        return Err(crate::failure::Failure(
            3,
            "java.lang.IllegalArgumentException: Array of PL values must contain at least two elements.".into(),
        ));
    }
    let (mut first, mut second) = (plValues[0], plValues[1]);
    if first > second {
        std::mem::swap(&mut first, &mut second);
    }
    for &candidate in &plValues[2..] {
        if candidate < second {
            second = candidate;
            if candidate <= first {
                second = first;
                first = candidate;
            }
        }
    }
    Ok(second.wrapping_sub(first))
}
