//! Linear bins in 0.005 steps. Round in the same order as MathUtils.roundToNDecimalPlaces.
use super::*;
use rupicard_jdk::java::lang::math::round_f64;
pub(super) fn states() -> Vec<String> {
    let mut names = Vec::new();
    let mut x = 0.;
    while x <= 1.005 {
        names.push(crate::annotation_utils_native::formatThreeDecimals(x));
        x += 0.005;
    }
    names
}
pub(super) fn getRelevantStates(eval: &VC) -> Option<usize> {
    let observed = eval
        .getAttributeAsDoubleList("AF", 0.0)
        .ok()?
        .into_iter()
        .flatten()
        .reduce(|a, b| {
            if a.is_nan() || b.is_nan() {
                f64::NAN
            } else {
                a.max(b)
            }
        })?;
    let scaled = observed / 5.0;
    if !scaled.is_finite() {
        return if scaled.is_nan() { Some(0) } else { None };
    }
    let ulp = f64::from_bits(scaled.abs().to_bits() + 1) - scaled.abs();
    usize::try_from(round_f64((scaled + ulp) * 1000.0)).ok()
}
