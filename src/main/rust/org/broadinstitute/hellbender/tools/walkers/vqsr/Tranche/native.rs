//! Tranche.java numeric readers and Locale.US writer without a JVM.
use super::{bad, field, Bindings, Mode};
use crate::{
    annotation_utils_native::{formatFourDecimals, formatTwoDecimals},
    failure::{Failure, HtsResult},
    truth_sensitivity_tranche::TruthSensitivityTranche,
};
use ruhtsjdk::htsjdk::samtools::util::FormatUtil;
use rupicard_jdk::java::lang::{double, integer, j_str::JStr};
use std::fmt::Write;

fn invalid(key: &str) -> Failure {
    bad(format!(
        "Malformed tranches file. Invalid value for key {key}"
    ))
}

pub(crate) fn getRequiredDouble(bindings: &Bindings, key: &str) -> HtsResult<f64> {
    parseDouble(field(bindings, key, None)?, key)
}

pub(crate) fn parseDouble(value: &str, key: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(value)).map_err(|_| invalid(key))
}

pub(crate) fn getOptionalDouble(bindings: &Bindings, key: &str, default: f64) -> HtsResult<f64> {
    if bindings.contains_key(key) {
        getRequiredDouble(bindings, key)
    } else {
        Ok(default)
    }
}

pub(crate) fn getRequiredLong(bindings: &Bindings, key: &str) -> HtsResult<i64> {
    FormatUtil::new()
        .parseLong(field(bindings, key, None)?)
        .map_err(|_| invalid(key))
}

pub(crate) fn getOptionalLong(bindings: &Bindings, key: &str, default: i64) -> HtsResult<i64> {
    if bindings.contains_key(key) {
        getRequiredLong(bindings, key)
    } else {
        Ok(default)
    }
}

pub(crate) fn getOptionalInteger(bindings: &Bindings, key: &str, default: i32) -> HtsResult<i32> {
    match bindings.get(key) {
        Some(&s) => integer::parseInt(&JStr::from(s)).map_err(|_| invalid(key)),
        None => Ok(default),
    }
}

pub(crate) fn tranchesString(rows: &mut [TruthSensitivityTranche], model: Mode) -> String {
    rows.sort_by_key(|row| row.data.callsAtTruthSites);
    render(rows.iter().map(|r| (r.getTrancheIndex(), &r.data)), model)
}

pub(crate) fn vqslodTranchesString(rows: &mut [crate::tranche::Tranche], model: Mode) -> String {
    rows.sort_by_key(|r| r.callsAtTruthSites);
    render(rows.iter().map(|r| (r.minVQSLod, r)), model)
}

fn render<'a>(
    rows: impl Iterator<Item = (f64, &'a crate::tranche::Tranche)>,
    model: Mode,
) -> String {
    let mut text = String::new();
    let mut prev = formatTwoDecimals(0.0);
    for (value, data) in rows {
        let index = formatTwoDecimals(value);
        let model = model.name();
        writeln!(
            text,
            "{index},{},{},{},{},{},VQSRTranche{model}{prev}to{index},{model},{},{},{}",
            data.numKnown,
            data.numNovel,
            formatFourDecimals(data.knownTiTv),
            formatFourDecimals(data.novelTiTv),
            formatFourDecimals(data.minVQSLod),
            data.accessibleTruthSites,
            data.callsAtTruthSites,
            formatFourDecimals(data.getTruthSensitivity()),
        )
        .expect("writing a String cannot fail");
        prev = index;
    }
    text
}

pub(crate) fn getRequiredInteger(bindings: &Bindings, key: &str) -> HtsResult<i32> {
    integer::parseInt(&JStr::from(field(bindings, key, None)?)).map_err(|_| invalid(key))
}
