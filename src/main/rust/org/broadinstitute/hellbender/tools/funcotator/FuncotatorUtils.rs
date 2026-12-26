//! VCF decoding used by FilterFuncotations.
use super::{
    exception,
    funcotation_map::{createAsAllTableFuncotationsFromVcf, FuncotationMap},
    HtsResult, Value, VC,
};
pub(super) const FUNCOTATOR_VCF_FIELD_NAME: &str = "FUNCOTATION";
pub(super) const SHOULD_NEVER_REACH_HERE: &str =
    "org.broadinstitute.hellbender.exceptions.GATKException$ShouldNeverReachHereException";
pub(super) fn extractFuncotatorKeysFromHeaderDescription(
    description: &str,
) -> HtsResult<Vec<&str>> {
    let names = description.split(": ").nth(1).ok_or_else(|| {
        exception(
            "java.lang.ArrayIndexOutOfBoundsException",
            "Index 1 out of bounds for length 1",
        )
    })?;
    Ok(names.split('|').collect())
}
pub(super) fn createAlleleToFuncotationMapFromFuncotationVcfAttribute<'a>(
    keys: &[&'a str],
    v: &'a VC,
    transcript: &str,
) -> HtsResult<Vec<FuncotationMap<'a>>> {
    let alleles = match v.getAttribute(FUNCOTATOR_VCF_FIELD_NAME) {
        None | Some(Value::Null) => &[][..],
        Some(Value::List(list)) => list.as_slice(),
        Some(single) => std::slice::from_ref(single),
    };
    if alleles.len() != v.getAlternateAlleles().len() {
        return Err(exception(
            SHOULD_NEVER_REACH_HERE,
            "Could not parse FUNCOTATION field properly.",
        ));
    }
    // Each alternate allele has its own map. No transcript is merged between alleles.
    alleles
        .iter()
        .map(|attribute| match attribute {
            Value::String(text) => createAsAllTableFuncotationsFromVcf(transcript, keys, text),
            Value::Missing => createAsAllTableFuncotationsFromVcf(transcript, keys, "."),
            _ => Err(exception(
                SHOULD_NEVER_REACH_HERE,
                "Could not parse FUNCOTATION field properly.",
            )),
        })
        .collect()
}

pub(crate) mod variants {
    use std::borrow::Cow;
    use std::fmt::Write;

    pub(crate) fn sanitizeFuncotationFieldForVcf(value: &str) -> Cow<'_, str> {
        fn escaped(c: char) -> bool {
            matches!(c, ',' | ';' | '=' | '\t' | '|' | ' ' | '\n' | '#')
        }
        if !value.contains(escaped) {
            return Cow::Borrowed(value);
        }
        let mut out = String::with_capacity(value.len());
        for c in value.chars() {
            if escaped(c) {
                write!(out, "_%{:02X}_", c as u32).unwrap()
            } else {
                out.push(c)
            }
        }
        Cow::Owned(out)
    }

    pub(crate) fn getNonOverlappingAltAlleleBaseString(
        first: &str,
        second: &str,
        copy_ref: bool,
    ) -> String {
        let reverse = first.as_bytes()[0] != second.as_bytes()[0];
        let mut out = String::new();
        let mut different = false;
        for i in 0..first.len().max(second.len()) {
            let base = |s: &str| {
                if i >= s.len() {
                    None
                } else {
                    Some(s.as_bytes()[if reverse { s.len() - 1 - i } else { i }])
                }
            };
            let Some(b) = base(second) else {
                if copy_ref {
                    out.push_str(if reverse {
                        &first[..first.len() - i]
                    } else {
                        &first[i..]
                    })
                }
                break;
            };
            if base(first) != Some(b) {
                out.push(char::from(b));
                different = true
            } else if different {
                out.push_str(if reverse {
                    &second[..second.len() - i]
                } else {
                    &second[i..]
                });
                break;
            }
        }
        if reverse {
            out.chars().rev().collect()
        } else {
            out
        }
    }

    pub(crate) fn createSpliceSiteCodonChange(
        variant_start: i32,
        exon_number: usize,
        start: i32,
        end: i32,
        reverse: bool,
        deletion: bool,
    ) -> String {
        let l = (start - variant_start).abs();
        let r = (end - variant_start).abs();
        let mut plus = (r < l) ^ reverse;
        let mut offset = l.min(r);
        if deletion {
            offset += if plus { 1 } else { -1 }
        }
        if offset < 0 {
            plus = !plus
        }
        format!(
            "c.e{}{}{}",
            exon_number,
            if plus { '+' } else { '-' },
            offset.abs()
        )
    }
}
