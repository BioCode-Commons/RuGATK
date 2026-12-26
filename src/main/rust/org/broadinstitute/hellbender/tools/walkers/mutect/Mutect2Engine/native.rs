//! Numeric resource attributes used by CreateSomaticPanelOfNormals.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantAttribute as Value, VariantContext};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};

pub(crate) fn getAttributeAsDoubleList(
    vc: &VariantContext,
    key: &str,
    defaultValue: f64,
) -> HtsResult<Vec<f64>> {
    vc.getCommonInfo().getAttributeAsList(key).into_iter().map(|v| match v {
        Value::Null | Value::Missing => Ok(defaultValue),
        Value::Integer(x) => Ok(f64::from(x)),
        Value::Long(x) => Ok(x as f64),
        Value::Float(x) => Ok(f64::from(x)),
        Value::Double(x) => Ok(x),
        Value::String(s) if s == "." => Ok(defaultValue),
        Value::String(s) => parseDouble(&JStr::from(s.as_str())).map_err(|_| {
            let s = s.trim_matches(|c| c <= ' ');
            exception("java.lang.NumberFormatException", if s.is_empty() {
                "empty String".to_owned()
            } else {
                format!("For input string: \"{s}\"")
            })
        }),
        _ => Err(exception("java.lang.ClassCastException", "Cannot cast resource value to String")),
    }).collect()
}
