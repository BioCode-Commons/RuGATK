//! Gauss-Legendre integration with the callback order of GATK IntegrationUtils.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use commons_math::integration::{GaussError, GaussIntegrator, GaussIntegratorFactory};

static INTEGRATOR_FACTORY: GaussIntegratorFactory = GaussIntegratorFactory::new();

fn gauss_failure(error: GaussError) -> Failure {
    Failure(3, error.to_string())
}

fn evaluate<E>(
    rule: GaussIntegrator,
    mut integrand: impl FnMut(f64) -> Result<f64, E>,
) -> Result<f64, E> {
    // MathUtils.applyToArrayInPlace completes before dotProduct. On a callback
    // failure no products have been evaluated, even for earlier points.
    let mut values = Vec::with_capacity(rule.points().len());
    for &x in rule.points() {
        values.push(integrand(x)?);
    }

    // MathArrays.ebeMultiply(weights, values) followed by MathUtils.sum.
    // Reuse the private callback results and retain the Java operand order.
    for (&weight, value) in rule.weights().iter().zip(&mut values) {
        *value = weight * *value;
    }
    Ok(values.iter().fold(0.0, |sum, &value| sum + value))
}

pub fn integrate(
    mut integrand: impl FnMut(f64) -> f64,
    lowerBound: f64,
    upperBound: f64,
    numPoints: i32,
) -> Result<f64, GaussError> {
    let rule = INTEGRATOR_FACTORY.legendre(numPoints, lowerBound, upperBound)?;
    evaluate(rule, |x| Ok(integrand(x)))
}

/// A Java callback can be null or throw. Preserve a callback's original failure.
pub fn try_integrate(
    integrand: Option<&mut dyn FnMut(f64) -> HtsResult<f64>>,
    lowerBound: f64,
    upperBound: f64,
    numPoints: i32,
) -> HtsResult<f64> {
    let rule = INTEGRATOR_FACTORY
        .legendre(numPoints, lowerBound, upperBound)
        .map_err(gauss_failure)?;
    // Binding integrand::applyAsDouble checks its receiver after rule creation.
    let integrand = integrand.ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    evaluate(rule, integrand)
}

fn evaluate2d<E>(
    xRule: GaussIntegrator,
    yRule: GaussIntegrator,
    mut getIntegrand: impl FnMut(f64, f64) -> Result<f64, E>,
) -> Result<f64, E> {
    let mut integral = 0.0;
    for (&x, &wx) in xRule.points().iter().zip(xRule.weights()) {
        for (&y, &wy) in yRule.points().iter().zip(yRule.weights()) {
            let integrand = getIntegrand(x, y)?;
            integral += wx * wy * integrand;
        }
    }
    Ok(integral)
}

pub fn integrate2d(
    mut getIntegrand: impl FnMut(f64, f64) -> f64,
    xLowerBound: f64,
    xUpperBound: f64,
    xNumPoints: i32,
    yLowerBound: f64,
    yUpperBound: f64,
    yNumPoints: i32,
) -> Result<f64, GaussError> {
    let xRule = INTEGRATOR_FACTORY.legendre(xNumPoints, xLowerBound, xUpperBound)?;
    let yRule = INTEGRATOR_FACTORY.legendre(yNumPoints, yLowerBound, yUpperBound)?;
    evaluate2d(xRule, yRule, |x, y| Ok(getIntegrand(x, y)))
}

/// Validate the x rule and then the y rule before the first callback.
pub fn try_integrate2d(
    getIntegrand: Option<&mut dyn FnMut(f64, f64) -> HtsResult<f64>>,
    xLowerBound: f64,
    xUpperBound: f64,
    xNumPoints: i32,
    yLowerBound: f64,
    yUpperBound: f64,
    yNumPoints: i32,
) -> HtsResult<f64> {
    let xRule = INTEGRATOR_FACTORY
        .legendre(xNumPoints, xLowerBound, xUpperBound)
        .map_err(gauss_failure)?;
    let yRule = INTEGRATOR_FACTORY
        .legendre(yNumPoints, yLowerBound, yUpperBound)
        .map_err(gauss_failure)?;
    let getIntegrand = getIntegrand.ok_or_else(|| {
        Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"java.util.function.ToDoubleBiFunction.applyAsDouble(Object, Object)\" ",
            "because \"getIntegrand\" is null"
        ).into())
    })?;
    evaluate2d(xRule, yRule, getIntegrand)
}
