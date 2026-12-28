//! PosteriorProbabilitiesUtils.parsePosteriorsIntoPhredSpace for reference blocks.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::PHRED_SCALED_POSTERIORS_KEY,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Genotype, VariantAttribute as Value};
use rupicard_jdk::java::lang::{integer, j_str::JStr};

// Java returns the genotype's actual PL array for a missing posterior. The
// block must distinguish that reference from a separately allocated int[].
pub(super) enum PhredPosteriors {
    UsePL,
    Values(Vec<i32>),
}

pub(super) fn parsePosteriorsIntoPhredSpace(
    genotype: &Genotype,
) -> HtsResult<Option<PhredPosteriors>> {
    // Fold HomRefBlock's hasExtendedAttribute check into this lookup. Absence
    // skips the PP update entirely, unlike a present key with a null value.
    genotype.withExtendedAttribute(PHRED_SCALED_POSTERIORS_KEY, |attribute| {
        let values = match attribute {
            None => return Ok(None),
            Some(Value::Null | Value::Missing) => return Ok(Some(PhredPosteriors::UsePL)),
            Some(Value::String(text)) => {
                if text.is_empty() {
                    return Err(Failure(
                        3,
                        "java.lang.StringIndexOutOfBoundsException: String index out of range: 0"
                            .into(),
                    ));
                }
                if text.starts_with('.') {
                    return Ok(Some(PhredPosteriors::UsePL));
                }
                // String.split(",") discards all trailing empty fields.
                let fields = text.trim_end_matches(',');
                if fields.is_empty() {
                    Vec::new()
                } else {
                    fields.split(',').map(parseInt).collect::<HtsResult<_>>()?
                }
            }
            Some(value) => extractInts(value)?,
        };
        Ok(Some(PhredPosteriors::Values(values)))
    })
}

fn parseInt(text: &str) -> HtsResult<i32> {
    // Parse the common ASCII case without constructing a Java-style string.
    // Keep Integer.parseInt for non-ASCII digits and its original diagnostics.
    text.parse::<i32>().or_else(|_| {
        integer::parseInt(&JStr::from(text)).map_err(|error| Failure(3, error.to_string()))
    })
}

#[cold]
fn className(value: &Value) -> &'static str {
    match value {
        Value::Null => "null",
        Value::Missing | Value::String(_) => "java.lang.String",
        Value::Integer(_) => "java.lang.Integer",
        Value::Long(_) => "java.lang.Long",
        Value::Float(_) => "java.lang.Float",
        Value::Double(_) => "java.lang.Double",
        Value::Boolean(_) => "java.lang.Boolean",
        Value::Character(_) => "java.lang.Character",
        Value::Allele(_) => "htsjdk.variant.variantcontext.SimpleAllele",
        Value::Likelihoods(_) => "htsjdk.variant.variantcontext.GenotypeLikelihoods",
        Value::List(_) | Value::Integers(_) | Value::Doubles(_) | Value::Alleles(_) => {
            "java.util.ArrayList"
        }
    }
}

#[cold]
fn badCast(value: &Value, target: &str) -> Failure {
    let source = className(value);
    let modules = if source.starts_with("htsjdk.") {
        format!("{source} is in unnamed module of loader 'app'; {target} is in module java.base of loader 'bootstrap'")
    } else {
        format!("{source} and {target} are in module java.base of loader 'bootstrap'")
    };
    Failure(
        3,
        format!("java.lang.ClassCastException: class {source} cannot be cast to class {target} ({modules})"),
    )
}

fn extractInts(value: &Value) -> HtsResult<Vec<i32>> {
    let empty = || {
        Failure(
            3,
            "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into(),
        )
    };
    let invalid = |name: &str| {
        Failure(
            3,
            format!("java.lang.IllegalStateException: BUG: The AC values should be an Integer, but was {name}"),
        )
    };
    let list = match value {
        Value::Integer(v) => return Ok(vec![*v]),
        Value::Integers(v) if v.is_empty() => return Err(empty()),
        Value::Integers(v) => return Ok(v.clone()),
        Value::Doubles(v) if v.is_empty() => return Err(empty()),
        Value::Doubles(_) => return Err(invalid("java.lang.Double")),
        Value::Alleles(v) if v.is_empty() => return Err(empty()),
        Value::Alleles(_) => return Err(invalid("htsjdk.variant.variantcontext.SimpleAllele")),
        Value::List(list) => list,
        _ => return Err(Failure(
            3,
            "java.lang.IllegalArgumentException: VCF does not have properly formatted MLEAC or AC."
                .into(),
        )),
    };
    // The first element determines the Java cast applied to every element.
    match list.first().ok_or_else(empty)? {
        Value::String(_) | Value::Missing => list
            .iter()
            .map(|item| match item {
                Value::String(text) => parseInt(text),
                Value::Missing => parseInt("."),
                Value::Null => Err(Failure(
                    3,
                    "java.lang.NumberFormatException: Cannot parse null string".into(),
                )),
                _ => Err(badCast(item, "java.lang.String")),
            })
            .collect(),
        Value::Integer(_) => list
            .iter()
            .map(|item| match item {
                Value::Integer(n) => Ok(*n),
                Value::Null => Err(Failure(
                    3,
                    "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.List.get(int)\" is null".into(),
                )),
                _ => Err(badCast(item, "java.lang.Integer")),
            })
            .collect(),
        Value::Null => Err(Failure(
            3,
            "java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of \"java.util.List.get(int)\" is null".into(),
        )),
        other => Err(invalid(className(other))),
    }
}
