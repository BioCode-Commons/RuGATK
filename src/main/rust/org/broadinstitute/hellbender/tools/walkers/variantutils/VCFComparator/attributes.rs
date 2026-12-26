//! VCFComparator INFO comparison, using the first differing expected key.
use super::*;
use crate::{
    annotation_utils_native::formatThreeDecimals, as_qual_by_depth_native, qual_by_depth_native,
};
use std::borrow::Cow;

fn asText(v: &Value) -> Cow<'_, str> {
    match v {
        Value::String(s) => Cow::Borrowed(s),
        Value::Missing => Cow::Borrowed("."),
        _ => Cow::Owned(v.to_string()),
    }
}
fn required<'a>(vc: &'a VariantContext, key: &str) -> HtsResult<&'a Value> {
    vc.getAttribute(key).ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"Object.toString()\" because the return value of \"java.util.Map.get(Object)\" is null"))
}
fn number(v: &str) -> HtsResult<f64> {
    double::parseDouble(&JStr::from(v)).map_err(|_| {
        exception(
            "java.lang.NumberFormatException",
            format!("For input string: \"{v}\""),
        )
    })
}
fn int(v: &str) -> HtsResult<i32> {
    integer::parseInt(&JStr::from(v)).map_err(|_| {
        exception(
            "java.lang.NumberFormatException",
            format!("For input string: \"{v}\""),
        )
    })
}
fn equalDouble(key: &str, a: f64, e: f64, delta: f64) -> HtsResult<()> {
    let diff = (a - e).abs();
    if diff > delta {
        return Err(user(format!(
            "Attribute {key} has difference {}, which is larger difference than allowed delta {}",
            formatThreeDecimals(diff),
            double::toString(delta)
        )));
    }
    Ok(())
}
fn listSize(v: Option<&Value>) -> usize {
    if let Some(Value::List(l)) = v {
        l.len()
    } else {
        1
    }
}
fn decodeRaw(v: &Value) -> Vec<Value> {
    let s = v.to_string().replace(['[', ']'], "");
    if s.is_empty() {
        Vec::new()
    } else {
        s.split('|').map(Value::from).collect()
    }
}
fn isQDacceptable(actual: f64, expected: f64, qual: f64, dp: i32, asAd: i32) -> bool {
    let diff = (expected - actual).abs();
    // fixTooHighQD returns its input below 35. Above this threshold the
    // following >34.9 branch accepts the site regardless of jitter.
    let qd = qual / f64::from(dp);
    expected > 25. || diff / expected < 0.01 || diff < 0.5 || qd.is_nan() || qd > 34.9 || asAd == 0
}
impl VCFComparator<'_> {
    fn isAttributeValueEqual(&self, key: &str, a: &Value, e: &Value) -> HtsResult<()> {
        let x = asText(a);
        let y = asText(e);
        if x == y || (self.allowNanMismatch && x == "." && y == "NaN") {
            Ok(())
        } else {
            Err(user(format!("Variant contexts have different attribute values for {key}: actual has {x} and expected has {y}")))
        }
    }
    pub(super) fn checkAttributes(
        &mut self,
        a: &VariantContext,
        e: &VariantContext,
        reverse: bool,
    ) -> HtsResult<()> {
        let calc = if reverse { a } else { e };
        let qual = calc.getPhredScaledQual();
        let dp = qual_by_depth_native::getDepth(calc.getGenotypes())?;
        let asAd = as_qual_by_depth_native::getAlleleDepths(calc.getGenotypes())?
            .unwrap_or_default()
            .into_iter()
            .fold(0i32, i32::wrapping_add);
        let aa = if reverse {
            a.getAlleles()
        } else {
            a.getAlternateAlleles()
        };
        let ea = if reverse {
            e.getAlleles()
        } else {
            e.getAlternateAlleles()
        };
        // A mismatch throws before the assignment, retaining the previous state.
        if let Some(an) = a.getAttribute("AN") {
            self.isAttributeValueEqual("AN", an, required(e, "AN")?)?
        }
        self.alleleNumberIsDifferent = false;
        if self.ignoreSomeMultiAllelics
            && a.hasAttribute("AC")
            && listSize(a.getAttribute("AC")) != listSize(e.getAttribute("AC"))
            && listSize(a.getAttribute("AC")) == aa.len()
        {
            return Ok(());
        }
        for key in ["InbreedingCoeff", "AS_InbreedingCoeff"] {
            let Some(x) = a.getAttribute(key) else {
                continue;
            };
            if key.starts_with("AS_") && matches!(x, Value::List(_)) {
                continue;
            }
            if key == "InbreedingCoeff" && !e.hasAttribute(key) {
                self.inbreedingCoeffIsDifferent = true;
                return Err(makeVariantExceptionFromDifference(key, x, "missing"));
            }
            let y = required(e, key)?;
            let r = equalDouble(key, number(&asText(x))?, number(&asText(y))?, 0.001);
            self.inbreedingCoeffIsDifferent = r.is_err();
            r?;
        }
        for k in e.attributeKeysInIterationOrder() {
            let key = k.as_str();
            let Some(x) = a.getAttribute(key) else {
                continue;
            };
            let y = required(e, key)?;
            if matches!(key, "AN" | "InbreedingCoeff")
                || (key == "AS_InbreedingCoeff" && !matches!(y, Value::List(_)))
                || self.ignoreAttributes.contains(k)
            {
                continue;
            }
            if (matches!(x, Value::List(_)) && matches!(y, Value::List(_))) || key == "AS_SB_TABLE"
            {
                let (xr, yr);
                let (xs, ys): (&[Value], &[Value]) =
                    if key == "AS_SB_TABLE" || (key.contains("AS_") && key.contains("RAW")) {
                        xr = decodeRaw(x);
                        yr = decodeRaw(y);
                        (&xr, &yr)
                    } else if let (Value::List(xs), Value::List(ys)) = (x, y) {
                        (xs, ys)
                    } else {
                        continue;
                    };
                if xs.len() != ys.len() && !key.contains("AS_") {
                    return Err(makeVariantExceptionFromDifference(
                        "attributes",
                        list(a.attributeKeysInIterationOrder()),
                        list(e.attributeKeysInIterationOrder()),
                    ));
                }
                if matches!(key, "AC" | "MLEAC") && !self.isACEqualEnough(xs, ys, aa, ea)? {
                    return Err(makeVariantExceptionFromDifference(key, list(xs), list(ys)));
                }
                let end = match key {
                    "RAW_GT_COUNT" => 3,
                    "RAW_MQandDP" => 2,
                    _ if self.ignoreNonRefData && aa.contains(&Allele::NON_REF_ALLELE) => {
                        ea.len().saturating_sub(1)
                    }
                    _ => ea.len(),
                };
                for i in 0..end {
                    let (Some(xi), Some(yi)) = (xs.get(i), ys.get(i)) else {
                        return Err(makeVariantExceptionFromDifference(key, x, y));
                    };
                    let xtext = asText(xi);
                    let ytext = asText(yi);
                    if key == "AS_InbreedingCoeff" {
                        equalDouble(
                            key,
                            number(&xtext)?,
                            number(&ytext)?,
                            self.inbreedingCoeffTolerance,
                        )?
                    }
                    if key.starts_with("AS_") && key.contains("RankSum") {
                        if !key.contains("RAW") {
                            if xtext == "NaN" {
                                equalDouble(
                                    key,
                                    number(&xtext)?,
                                    number(&ytext)?,
                                    self.ranksumTolerance,
                                )?;
                                continue;
                            }
                            self.warnAS()
                        } else {
                            if xtext.is_empty() && ytext.is_empty() {
                                continue;
                            }
                            if (xtext.is_empty() && ytext == "NaN")
                                || (ytext.is_empty() && xtext == "NaN")
                            {
                                self.warnAS()
                            }
                            if xtext != ytext {
                                return Err(makeVariantExceptionFromDifference(key, xi, yi));
                            }
                        }
                    }
                    if key == "AS_QD" {
                        // The Java caller discards the boolean result for list entries.
                        let _ = isQDacceptable(
                            number(&xtext)?,
                            number(&ytext)?,
                            qual,
                            int(&asText(required(e, "DP")?))?,
                            asAd,
                        );
                    } else if self.isAttributeValueEqual(key, xi, yi).is_err()
                        && !self.ignoreStarAttributes
                    {
                        let alt = aa.get(i).ok_or_else(|| {
                            exception(
                                "java.lang.IndexOutOfBoundsException",
                                format!("Index {i} out of bounds for length {}", aa.len()),
                            )
                        })?;
                        if *alt != Allele::SPAN_DEL {
                            return Err(makeVariantExceptionFromDifference(key, xi, yi));
                        }
                    }
                }
            } else {
                let result = if key.contains("RankSum") && !key.contains("AS_") {
                    equalDouble(
                        key,
                        number(&asText(x))?,
                        number(&asText(y))?,
                        self.ranksumTolerance,
                    )
                } else {
                    self.isAttributeValueEqual(key, x, y)
                };
                if let Err(err) = result {
                    if matches!(key, "QD" | "AS_QD") {
                        if isQDacceptable(number(&asText(x))?, number(&asText(y))?, qual, dp, asAd)
                        {
                            if !self.muteDiffs && warnEnabled() {
                                eprintln!("WARN  VCFComparator - {key} difference is within expected tolerances")
                            }
                            continue;
                        }
                        let adp = required(a, "DP")?;
                        let edp = required(e, "DP")?;
                        if self.isAttributeValueEqual("DP", adp, edp).is_err() {
                            if !isQDacceptable(
                                number(&asText(required(a, "QD")?))?,
                                number(&asText(required(a, "AS_QD")?))?,
                                qual,
                                dp,
                                asAd,
                            ) && warnEnabled()
                            {
                                eprintln!("WARN  VCFComparator - {key} difference (actual = {x} versus expected:{y} is larger than expected, but so is DP (actual={adp} versus expected:{edp})")
                            }
                            continue;
                        }
                    }
                    return Err(err);
                }
            }
        }
        Ok(())
    }
    fn warnAS(&self) {
        if !self.muteDiffs && !self.allowNanMismatch && warnEnabled() {
            eprintln!("WARN  VCFComparator - GATK version-specific NaN versus empty AS_RAW annotation discrepancy")
        }
    }
    fn isACEqualEnough(
        &mut self,
        x: &[Value],
        y: &[Value],
        aa: &[Allele],
        ea: &[Allele],
    ) -> HtsResult<bool> {
        if x.len() != y.len() {
            return Ok(false);
        }
        for (i, a) in aa.iter().enumerate() {
            if *a == Allele::SPAN_DEL {
                continue;
            }
            let missing = |n| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index {i} out of bounds for length {n}"),
                )
            };
            if a == ea.get(i).ok_or_else(|| missing(ea.len()))? {
                int(&asText(y.get(i).ok_or_else(|| missing(y.len()))?))?;
                int(&asText(x.get(i).ok_or_else(|| missing(x.len()))?))?;
            } else {
                self.throwOrWarn(user("Alleles are not ordered the same"))?;
                return Ok(false);
            }
        }
        Ok(true)
    }
}
