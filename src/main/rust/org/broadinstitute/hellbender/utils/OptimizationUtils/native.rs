//! Default univariate optimizer used for allele-fraction initialization.
use crate::failure::{Failure, HtsResult};
use commons_math::optim::{maximize, BrentError, UnivariatePointValuePair};

const DEFAULT_RELATIVE_TOLERANCE: f64 = 0.001;
const DEFAULT_ABSOLUTE_TOLERANCE: f64 = 0.001;
const DEFAULT_MAX_EVAL: usize = 1000;

pub fn argmax(
    function: impl FnMut(f64) -> HtsResult<f64>,
    min: f64,
    max_value: f64,
    guess: f64,
) -> HtsResult<f64> {
    Ok(max(function, min, max_value, guess)?.point)
}

pub fn max(
    function: impl FnMut(f64) -> HtsResult<f64>,
    min: f64,
    max: f64,
    guess: f64,
) -> HtsResult<UnivariatePointValuePair> {
    maximize(
        function,
        min,
        max,
        guess,
        DEFAULT_RELATIVE_TOLERANCE,
        DEFAULT_ABSOLUTE_TOLERANCE,
        DEFAULT_MAX_EVAL,
    )
    .map_err(|e| {
        let (class, message) = match e {
            BrentError::Objective(error) => return error,
            BrentError::TooManyEvaluations => (
                "TooManyEvaluationsException",
                "illegal state: maximal count (1,000) exceeded: evaluations".into(),
            ),
            BrentError::Interval => (
                "NumberIsTooLargeException",
                format!("{min} is larger than, or equal to, the maximum ({max})"),
            ),
            BrentError::Guess => (
                "OutOfRangeException",
                format!("{guess} out of [{min}, {max}] range"),
            ),
            BrentError::Tolerance => unreachable!("fixed positive tolerances"),
        };
        Failure(
            3,
            format!("org.apache.commons.math3.exception.{class}: {message}"),
        )
    })
}
