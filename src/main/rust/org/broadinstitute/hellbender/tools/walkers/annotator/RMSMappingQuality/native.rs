//! RMSMappingQuality reductions from GATK 4.7.0.0.
#![allow(non_snake_case)]

use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        MAPPING_QUALITY_DEPTH_DEPRECATED, MIN_DP_FORMAT_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
        RAW_RMS_MAPPING_QUALITY_DEPRECATED,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::util::FormatUtil,
    variant::{
        variantcontext::{VariantAttribute as Value, VariantContext},
        vcf::VCFConstants,
    },
};
use rupicard_jdk::java::lang::{double, j_str::JStr, math};
use std::sync::atomic::{AtomicBool, Ordering};

fn badInput(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Bad input: {message}"))
}

// The two legacy branches share RMSMappingQuality's static OneShotLogger.
fn warnOnce(warn: &mut impl FnMut(&str), message: &str) {
    static WARNED: AtomicBool = AtomicBool::new(false);
    if !WARNED.swap(true, Ordering::Relaxed) {
        warn(message);
    }
}

pub fn combineRawData<'a>(values: impl IntoIterator<Item = &'a str>) -> HtsResult<String> {
    let (mut squares, mut reads) = (0i64, 0i64);
    for raw in values {
        let [s, n] = parseRawDataString(raw)?;
        squares = squares.wrapping_add(s);
        reads = reads.wrapping_add(n);
    }
    Ok(format!("{squares},{reads}"))
}

pub fn finalizeRawData(
    vc: &VariantContext,
    allowOlderRawKeyValues: bool,
    warn: &mut impl FnMut(&str),
) -> HtsResult<Option<String>> {
    let raw = if let Some(value) = vc.getAttribute(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY) {
        // Presence of the primary key precludes the old behavior even if
        // its value is null. Borrow the normal merged string in place.
        match value {
            Value::Null => return Ok(None),
            Value::String(s) => parseRawDataString(s)?,
            other => parseRawDataString(&other.to_string())?,
        }
    } else if vc.hasAttribute(RAW_RMS_MAPPING_QUALITY_DEPRECATED) {
        if !allowOlderRawKeyValues {
            return Err(badInput(concat!(
                "Presence of '-RAW_MQ' annotation is detected. This GATK version expects key ",
                "RAW_MQandDP with a tuple of sum of squared MQ values and total reads over variant ",
                "genotypes as the value. This could indicate that the provided input was produced with an older version of GATK. ",
                "Use the argument '--allow-old-rms-mapping-quality-annotation-data' to override and attempt the deprecated MQ calculation. There ",
                "may be differences in how newer GATK versions calculate DP and MQ that may result in worse MQ results. Use at your own risk."
            )));
        }
        let old = vc.getAttributeAsString(RAW_RMS_MAPPING_QUALITY_DEPRECATED, None);
        let depth = if vc.hasAttribute(MAPPING_QUALITY_DEPTH_DEPRECATED) {
            warnOnce(warn, concat!(
                "Presence of MQ_DP key indicates that this tool may be running on an older output of ReblockGVCF ",
                "that may not have compatible annotations with this GATK version. Attempting to reformat MQ data."
            ));
            vc.getAttributeAsString(MAPPING_QUALITY_DEPTH_DEPRECATED, None)
                .ok_or_else(|| {
                    badInput(concat!(
                "MQ annotation data is not properly formatted. This version expects a ",
                "long tuple of sum of squared MQ values and total reads over variant genotypes."
            ))
                })?
        } else {
            warnOnce(warn, concat!(
                "MQ annotation data is not properly formatted. This GATK version expects key ",
                "RAW_MQandDP with a tuple of sum of squared MQ values and total reads over variant ",
                "genotypes as the value. Attempting to use deprecated MQ calculation."
            ));
            getNumOfReads(vc)?.to_string()
        };
        // Java resolves depth before parsing the old double. Only numeric
        // errors in the resulting long tuple are wrapped in BadInput.
        let text = old.as_deref().map(JStr::from);
        let sum = double::parseDouble(text.as_ref()).map_err(|e| Failure(3, e.to_string()))?;
        parseRawDataString(&format!("{},{depth}", math::round_f64(sum)))?
    } else {
        return Ok(None);
    };
    Ok(Some(makeFinalizedAnnotationString(raw[1], raw[0])))
}

fn makeFinalizedAnnotationString(numOfReads: i64, sumOfSquaredMQs: i64) -> String {
    // Unlike finalizeRawMQ, finalizeRawData also formats nonpositive depths.
    formatTwoDecimals(math::sqrt(sumOfSquaredMQs as f64 / numOfReads as f64))
}

/// GnarlyGenotyper removes both raw keys even when the combined depth
/// precludes a final MQ. The deprecated MQ_DP path keeps fractional sums.
pub fn finalizeRawMQ(vc: &VariantContext) -> HtsResult<ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder> {
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    let mq = if let Some(raw) = vc.getAttributeAsString(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, None) {
        let [sq, n] = parseRawDataString(&raw)?;
        (n > 0).then(|| makeFinalizedAnnotationString(n, sq))
    } else if vc.hasAttribute(MAPPING_QUALITY_DEPTH_DEPRECATED) {
        let n = vc.getAttributeAsInt(MAPPING_QUALITY_DEPTH_DEPRECATED, getNumOfReads(vc)? as i32).map_err(badInput)?;
        let old = vc.getAttributeAsString(RAW_RMS_MAPPING_QUALITY_DEPRECATED, None);
        let text = old.as_deref().map(JStr::from);
        let sq = double::parseDouble(text.as_ref()).map_err(|e| Failure(3, e.to_string()))?;
        Some(formatTwoDecimals(math::sqrt(sq / f64::from(n))))
    } else {
        return Ok(builder);
    };
    builder.rmAttribute(RAW_RMS_MAPPING_QUALITY_DEPRECATED).rmAttribute(RAW_MAPPING_QUALITY_WITH_DEPTH_KEY);
    if let Some(value) = mq {
        builder.attribute(VCFConstants::RMS_MAPPING_QUALITY_KEY, value);
    }
    Ok(builder)
}

fn parseRawDataString(rawDataString: &str) -> HtsResult<[i64; 2]> {
    // String.trim removes code units <= U+0020 before BRACKET_REGEX runs.
    let trimmed = rawDataString.trim_matches(|c: char| c <= ' ');
    let unbracketed;
    let text = if trimmed.contains(['[', ']']) {
        unbracketed = trimmed.replace(['[', ']'], "");
        unbracketed.as_str()
    } else {
        trimmed
    };
    // Java split(", *") drops trailing empty fields, except that an empty
    // input with no matching delimiter yields a single empty field.
    let mut pair = [""; 2];
    let mut count = usize::from(text.is_empty());
    for (i, field) in text.split(',').enumerate() {
        let field = if i == 0 {
            field
        } else {
            field.trim_start_matches(' ')
        };
        if !field.is_empty() {
            count = i + 1;
        }
        if let Some(slot) = pair.get_mut(i) {
            *slot = field;
        }
    }
    if count != 2 {
        return Err(badInput(format!(
            "Raw value for annotation has {count} values, expected 2"
        )));
    }
    let parse = |s: &str| {
        FormatUtil::new().parseLong(s).map_err(|_| {
            badInput(format!(
                "malformed {RAW_MAPPING_QUALITY_WITH_DEPTH_KEY} annotation: {rawDataString}"
            ))
        })
    };
    Ok([parse(pair[0])?, parse(pair[1])?])
}

fn parseLong(text: &str) -> HtsResult<i64> {
    FormatUtil::new()
        .parseLong(text)
        .map_err(|message| Failure(3, format!("java.lang.NumberFormatException: {message}")))
}

// VariantContextGetters.getAttributeAsLong uses Number.longValue for all
// numeric inputs, but requires a String for any other nonmissing value.
fn getAttributeAsLong(vc: &VariantContext, key: &str, defaultValue: i64) -> HtsResult<i64> {
    match vc.getAttribute(key) {
        None | Some(Value::Null | Value::Missing) => Ok(defaultValue),
        Some(Value::String(s)) if s == VCFConstants::MISSING_VALUE_v4 => Ok(defaultValue),
        Some(Value::String(s)) => parseLong(s),
        Some(Value::Integer(n)) => Ok(i64::from(*n)),
        Some(Value::Long(n)) => Ok(*n),
        Some(Value::Float(n)) => Ok(*n as i64),
        Some(Value::Double(n)) => Ok(*n as i64),
        // The remaining types all fail the same HTSJDK String cast.
        _ => vc
            .getAttributeAsInt(key, 0)
            .map(i64::from)
            .map_err(|e| Failure(3, format!("{}: {}", e.className(), e.getMessage()))),
    }
}

/// The getNumOfReads(vc, null) overload, reached only without RAW_MQandDP.
/// It subtracts hom-ref depth only, unlike the single-argument overload.
fn getNumOfReads(vc: &VariantContext) -> HtsResult<i64> {
    if !vc.hasAttribute(VCFConstants::DEPTH_KEY) {
        return Ok(-1);
    }
    let mut reads = getAttributeAsLong(vc, VCFConstants::DEPTH_KEY, -1)?;
    if vc.hasGenotypes() {
        let genotypes = vc.getGenotypes().iterator().map_err(|e| {
            Failure(
                3,
                match e.getMessage() {
                    Some(message) => format!("{}: {message}", e.className()),
                    None => e.className().to_owned(),
                },
            )
        })?;
        for gt in genotypes {
            if !gt.isHomRef() {
                continue;
            }
            let depth = match gt.getExtendedAttribute(MIN_DP_FORMAT_KEY) {
                Some(Value::Null) => return Err(Failure(3,
                    r#"java.lang.NullPointerException: Cannot invoke "Object.toString()" because the return value of "htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)" is null"#.into(),
                )),
                Some(Value::Integer(n)) => i64::from(n),
                Some(Value::Long(n)) => n,
                Some(Value::String(s)) => parseLong(&s)?,
                Some(value) => parseLong(&value.to_string())?,
                None if gt.hasDP() => i64::from(gt.getDP()),
                None => continue,
            };
            reads = reads.wrapping_sub(depth);
        }
    }
    Ok(if reads <= 0 { -1 } else { reads })
}

/// No reads omits MQ, while nonempty evidence containing only unavailable
/// mapping qualities produces the raw pair (0,0) and the final value NaN.
#[cfg(feature = "jvm-free")]
pub fn calculateRawData(mappingQualities: impl IntoIterator<Item = i32>) -> Option<[i64; 2]> {
    let mut hasEvidence = false;
    let (mut squareSum, mut numReadsUsed) = (0_i64, 0_i64);
    for quality in mappingQualities {
        hasEvidence = true;
        if quality != crate::quality_utils::MAPPING_QUALITY_UNAVAILABLE {
            let mq = i64::from(quality);
            squareSum = squareSum.wrapping_add(mq * mq);
            numReadsUsed = numReadsUsed.wrapping_add(1);
        }
    }
    hasEvidence.then_some([squareSum, numReadsUsed])
}

#[cfg(feature = "jvm-free")]
pub fn annotateRawData(mappingQualities: impl IntoIterator<Item = i32>) -> Option<String> {
    let [squares, count] = calculateRawData(mappingQualities)?;
    Some(format!("{squares},{count}"))
}

#[cfg(feature = "jvm-free")]
pub fn annotate(mappingQualities: impl IntoIterator<Item = i32>) -> Option<String> {
    let [squares, count] = calculateRawData(mappingQualities)?;
    Some(makeFinalizedAnnotationString(count, squares))
}
