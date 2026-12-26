//! Numeric argument checks from ParamUtils.java used by copy-number tools.
//! The comparisons return the original value, including the sign of -0.0.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use std::fmt::Display;

fn validateArg(condition: bool, message: impl Display) -> HtsResult<()> {
    if condition {
        Ok(())
    } else {
        Err(Failure(3, format!("java.lang.IllegalArgumentException: {message}")))
    }
}

pub(crate) fn inRange<T: PartialOrd>(val: T, min: T, max: T, message: impl Display) -> HtsResult<T> {
    // In particular, do not rewrite this as !(val < min || val > max):
    // an unordered comparison must reject NaN.
    validateArg(val >= min && val <= max, message)?;
    Ok(val)
}

pub(crate) fn isPositiveOrZero<T: PartialOrd + Default>(
    val: T,
    message: impl Display,
) -> HtsResult<T> {
    validateArg(val >= T::default(), message)?;
    Ok(val)
}

pub(crate) fn isPositive<T: PartialOrd + Default>(val: T, message: impl Display) -> HtsResult<T> {
    validateArg(val > T::default(), message)?;
    Ok(val)
}

pub(crate) fn isFinite(val: f64, message: impl Display) -> HtsResult<f64> {
    validateArg(val.is_finite(), message)?;
    Ok(val)
}
