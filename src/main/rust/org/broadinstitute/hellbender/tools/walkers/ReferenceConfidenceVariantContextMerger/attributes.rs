//! Germline INFO aggregation in ReferenceConfidenceVariantContextMerger.
#![allow(non_snake_case)]

use super::{error, parseDepth, VCWithNewAlleles};
use crate::{
    failure::HtsResult,
    gatk_vcf_constants as keys,
    variant_annotator_engine_native::{
        combineAnnotations, isRequestedReducibleRawKey, InfoFieldAnnotation, RawAnnotationMap,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Allele, VariantAttribute as Value, VariantAttributes},
    vcf::{VCFHeader, VCFHeaderLineType as Type},
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{borrow::Cow, cmp::Ordering, fmt::Write};

#[derive(Default)]
pub(super) struct AnnotationMap<'a> {
    // Preserve first occurrence for the order of median evaluations.
    numeric: Vec<(&'a str, Vec<Value>)>,
    raw: RawAnnotationMap<'a>,
}

#[derive(Default)]
pub(super) struct Warnings {
    invalid: bool,
    missing: bool,
    alleleSpecific: bool,
}

fn parseNumericInfoAttributeValue(kind: Option<Type>, text: &str) -> Option<Value> {
    let kind = kind.unwrap_or_else(|| {
        if text.contains('.') {
            Type::Float
        } else {
            Type::Integer
        }
    });
    match kind {
        Type::Integer => parseDepth(text).ok().map(Value::Integer),
        Type::Float => double::parseDouble(&JStr::from(text))
            .ok()
            .map(Value::Double),
        _ => None,
    }
}

fn numericValue(kind: Option<Type>, value: &Value, values: &mut Vec<Value>) -> bool {
    // These decoded BCF scalars already have the declared boxed type.
    // Re-parsing Double.toString would return the original number.
    let text = match value {
        Value::Integer(n) if kind == Some(Type::Integer) => {
            values.push(Value::Integer(*n));
            return true;
        }
        Value::Double(n) if kind == Some(Type::Float) => {
            values.push(Value::Double(*n));
            return true;
        }
        Value::Double(n) => Cow::Owned(double::toString(*n)),
        Value::Float(n) => Cow::Owned(double::floatToString(*n)),
        Value::String(s) => Cow::Borrowed(s.as_str()),
        other => Cow::Owned(other.to_string()),
    };
    let mut add = |part: &str| {
        if let Some(number) = parseNumericInfoAttributeValue(kind, part) {
            values.push(number);
            true
        } else {
            false
        }
    };
    if text.contains(',') {
        // A bad member stops processing this attribute but the preceding
        // members remain in the Java list. In particular do not trim spaces.
        text.split(['[', ',', ']'])
            .filter(|s| !s.is_empty())
            .all(&mut add)
    } else {
        add(&text)
    }
}

fn rawString(value: &Value) -> HtsResult<Cow<'_, str>> {
    let mut out = String::new();
    let mut field = |i: usize, v: &Value| -> HtsResult<()> {
        if i != 0 {
            out.push(',');
        }
        match v {
            Value::Null => return Err(error("java.lang.NullPointerException")),
            Value::String(s) => out.push_str(s),
            Value::Double(x) => out.push_str(&double::toString(*x)),
            Value::Float(x) => out.push_str(&double::floatToString(*x)),
            v => write!(&mut out, "{v}").unwrap(),
        }
        Ok(())
    };
    match value {
        Value::String(s) => return Ok(Cow::Borrowed(s)),
        Value::Null => return Ok(Cow::Borrowed("")),
        Value::List(list) => {
            for (i, v) in list.iter().enumerate() {
                field(i, v)?;
            }
        }
        Value::Integers(list) => {
            for (i, n) in list.iter().enumerate() {
                field(i, &Value::Integer(*n))?;
            }
        }
        Value::Doubles(list) => {
            for (i, n) in list.iter().enumerate() {
                field(i, &Value::Double(*n))?;
            }
        }
        Value::Alleles(list) => {
            for (i, a) in list.iter().enumerate() {
                field(i, &Value::Allele(a.clone()))?;
            }
        }
        other => field(0, other)?,
    }
    Ok(Cow::Owned(out))
}

impl<'a> AnnotationMap<'a> {
    pub(super) fn addReferenceConfidenceAttributes(
        &mut self,
        pair: &'a VCWithNewAlleles<'_>,
        header: &VCFHeader,
        annotations: &[InfoFieldAnnotation],
        warnings: &mut Warnings,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<()> {
        let vc = pair.vc;
        for key in vc.attributeKeysInIterationOrder() {
            let key = key.as_str();
            if matches!(
                key,
                keys::TUMOR_LOG_10_ODDS_KEY
                    | "SQ"
                    | keys::POPULATION_AF_KEY
                    | keys::MEDIAN_MAPPING_QUALITY_KEY
                    | keys::MEDIAN_BASE_QUALITY_KEY
                    | keys::MEDIAN_READ_POSITON_KEY
                    | keys::MEDIAN_FRAGMENT_LENGTH_KEY
            ) {
                continue;
            }
            let Some(value) = vc.getAttribute(key) else {
                continue;
            };
            if isRequestedReducibleRawKey(annotations, key) {
                self.raw
                    .entry(key)
                    .or_default()
                    .push((&pair.newAlleles, rawString(value)?));
                continue;
            }
            let kind = header.getInfoHeaderLine(key).map(|line| line.getType());
            if kind.is_none() && !warnings.missing {
                warn(&format!("At least one attribute was found ({key}) for which there is no corresponding header line"));
                warnings.missing = true;
            }
            let values = if let Some(i) = self.numeric.iter().position(|x| x.0 == key) {
                &mut self.numeric[i].1
            } else {
                self.numeric.push((key, Vec::new()));
                &mut self.numeric.last_mut().unwrap().1
            };
            if !numericValue(kind, value, values) {
                if !warnings.invalid {
                    warn(&format!(
                        "Detected invalid annotations: When trying to merge variant contexts at location {}:{} the annotation {key}={value} was not a numerical value and was ignored",
                        vc.getContig(), vc.getStart()
                    ));
                    warnings.invalid = true;
                }
                if key.starts_with("AS_") && !warnings.alleleSpecific {
                    warn(&format!(
                        "Reducible annotation '{key}' detected, add -G StandardAnnotation -G AS_StandardAnnotation to the command to annotate in the final VC with this annotation."
                    ));
                    warnings.alleleSpecific = true;
                }
            }
        }
        Ok(())
    }

    pub(super) fn mergeAttributes(
        self,
        depth: i32,
        alleles: &[Allele],
        annotations: &[InfoFieldAnnotation],
    ) -> HtsResult<VariantAttributes> {
        let mut result = combineAnnotations(annotations, alleles, self.raw)?;
        for (key, mut values) in self.numeric {
            if values.is_empty() {
                continue;
            }
            if values.len() > 1 {
                // A missing header may infer a different boxed type per item.
                // Java Comparable cannot order a Double and an Integer.
                let int = matches!(values[0], Value::Integer(_));
                if values.iter().any(|v| int != matches!(v, Value::Integer(_))) {
                    let (left, right) = if int {
                        ("Integer", "Double")
                    } else {
                        ("Double", "Integer")
                    };
                    return Err(error(format!("java.lang.ClassCastException: class java.lang.{left} cannot be cast to class java.lang.{right} (java.lang.{left} and java.lang.{right} are in module java.base of loader 'bootstrap')")));
                }
                values.sort_by(|a, b| match (a, b) {
                    (Value::Integer(a), Value::Integer(b)) => a.cmp(b),
                    (Value::Double(a), Value::Double(b)) => match (a.is_nan(), b.is_nan()) {
                        (true, true) => Ordering::Equal,
                        (true, false) => Ordering::Greater,
                        (false, true) => Ordering::Less,
                        _ => a.total_cmp(b),
                    },
                    _ => unreachable!("numeric INFO"),
                });
            }
            // Utils.getMedianValue takes the upper middle element for even n.
            let value = values.swap_remove(values.len() / 2);
            result.insert(key.to_owned(), value);
        }
        if depth > 0 {
            result.insert("DP".into(), Value::String(depth.to_string()));
        }
        removeStaleAttributesAfterMerge(&mut result);
        Ok(result)
    }
}

fn removeStaleAttributesAfterMerge(values: &mut VariantAttributes) {
    for key in [
        "AC",
        "AF",
        "AN",
        keys::MLE_ALLELE_COUNT_KEY,
        keys::MLE_ALLELE_FREQUENCY_KEY,
        "END",
        keys::EVENT_COUNT_IN_HAPLOTYPE_KEY,
        keys::EVENT_COUNT_IN_REGION_KEY,
    ] {
        values.remove(key);
    }
}
