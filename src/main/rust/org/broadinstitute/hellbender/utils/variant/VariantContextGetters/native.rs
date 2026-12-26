//! VariantContextGetters conversions for native HTSJDK attributes.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute as Value;

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn getAttributeAsDoubleArray(
    genotype: &ruhtsjdk::htsjdk::variant::variantcontext::Genotype,
    key: &str,
    missingValue: f64,
) -> crate::failure::HtsResult<Option<Vec<f64>>> {
    genotype.withExtendedAttribute(key, |value| attributeValueToDoubleArray(value, key, missingValue))
}

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) fn attributeValueToDoubleArray(
    value: Option<&Value>,
    key: &str,
    missingValue: f64,
) -> crate::failure::HtsResult<Option<Vec<f64>>> {
    use crate::queryname_sam::exception;
    use rupicard_jdk::java::lang::{double, j_str::JStr};
    let parse = |raw: &str| {
        if raw == "." { return Ok(missingValue); }
        double::parseDouble(&JStr::from(raw)).map_err(|_| exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!("INFO annotation '{key}' contains a non-double value '{raw}'")
        ))
    };
    let text = match value {
        None | Some(Value::Null) => return Ok(None),
        Some(Value::Doubles(v)) => return Ok(Some(v.clone())),
        Some(Value::Integers(v)) => return Ok(Some(v.iter().copied().map(f64::from).collect())),
        Some(v) => v.to_string(),
    };
    let text = text.trim_matches(|c| c <= ' ').replace(['[', ']'], "");
    let fields = text.trim_end_matches(',');
    if fields.is_empty() && !text.is_empty() { return Ok(Some(Vec::new())); }
    fields.split(',').map(parse).collect::<crate::failure::HtsResult<Vec<_>>>().map(Some)
}

pub fn attributeToList(attribute: Value) -> Vec<Value> {
    match attribute {
        Value::Null => Vec::new(),
        Value::List(list) => list,
        Value::Integers(v) => v.into_iter().map(Value::Integer).collect(),
        Value::Doubles(v) => v.into_iter().map(Value::Double).collect(),
        Value::Alleles(v) => v.into_iter().map(Value::Allele).collect(),
        Value::String(text) if text.contains(',') => {
            // Java String.split(",") removes trailing empty fields, but
            // retains interior empty fields. A string without commas is a singleton.
            let fields = text.trim_end_matches(',');
            if fields.is_empty() {
                Vec::new()
            } else {
                fields
                    .split(',')
                    .map(|v| Value::String(v.to_owned()))
                    .collect()
            }
        }
        scalar => vec![scalar],
    }
}

// Integer.parseInt(String.valueOf(...)) is stricter than the deprecated
// HTSJDK integer getter: only an absent (null) field takes the default.
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn getAttributeAsInt(
    genotype: &ruhtsjdk::htsjdk::variant::variantcontext::Genotype,
    key: &str,
    defaultValue: i32,
) -> crate::failure::HtsResult<i32> {
    use crate::queryname_sam::exception;
    use rupicard_jdk::java::lang::{integer, j_str::JStr};
    genotype.withExtendedAttribute(key, |v| {
        let text = match v {
            None | Some(Value::Null) => return Ok(defaultValue),
            Some(Value::Integer(n)) => return Ok(*n),
            Some(value) => value.to_string(),
        };
        integer::parseInt(&JStr::from(text.as_str())).map_err(|_| {
            exception(
                "java.lang.NumberFormatException",
                format!("attribute '{key}' does not have a valid integer value: '{text}'"),
            )
        })
    })
}
