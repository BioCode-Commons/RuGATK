//! AS_QualByDepth for joint genotyping.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatTwoDecimals,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        AS_QUAL_BY_DEPTH_KEY, AS_QUAL_KEY, AS_RAW_QUAL_APPROX_KEY, AS_VARIANT_DEPTH_KEY,
    },
    qual_by_depth_native::fixTooHighQD,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypesContext, VariantAttribute as Value, VariantAttributes, VariantContext,
};
use crate::utils::GaussianSource;
use rupicard_jdk::java::lang::{integer, j_str::JStr};

fn parseInt(s: &str) -> HtsResult<i32> {
    s.parse::<i32>()
        .or_else(|_| integer::parseInt(&JStr::from(s)).map_err(|e| Failure(3, e.to_string())))
}

/// Values are indexed by the original row's remapped alleles. A repeated
/// allele in one row replaces its own value before different rows are added.
pub fn combineRawData<'a>(
    targets: &[Allele],
    rows: impl IntoIterator<Item = (&'a [Allele], &'a str)>,
) -> HtsResult<String> {
    let mut combined = vec![0i32; targets.len()];
    let mut parsed = Vec::new();
    for (alleles, raw) in rows {
        parsed.clear();
        let text = raw.trim_end_matches('|');
        if text.is_empty() && !raw.is_empty() {
            continue;
        }
        for (i, field) in text.split('|').enumerate() {
            if i >= alleles.len() {
                return Err(Failure(3, format!(
                    "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", alleles.len()
                )));
            }
            parsed.push(if matches!(field, "" | ".") {
                0
            } else {
                parseInt(field)?
            });
        }
        for (target, total) in targets.iter().zip(&mut combined) {
            if let Some(i) = alleles[..parsed.len()].iter().rposition(|a| a == target) {
                *total = total.wrapping_add(parsed[i]);
            }
        }
    }
    Ok(combined
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join("|"))
}

/// Remove reference depth and the trailing NON_REF depth from a reblocked
/// gVCF. Java's String.split discards trailing empty tokens.
pub fn finalizeRawGVCFVarDPValues(raw: &str, expectedFinalAlleleCount: usize) -> Option<String> {
    let values: Vec<_> = raw.trim_end_matches('|').split('|').collect();
    (expectedFinalAlleleCount > 0 && values.len() == expectedFinalAlleleCount + 1)
        .then(|| values[1..expectedFinalAlleleCount].join(","))
}

pub fn parseQualList(vc: &VariantContext) -> HtsResult<Vec<i32>> {
    if vc.hasAttribute(AS_QUAL_KEY) {
        let list = vc.getAttributeAsList(AS_QUAL_KEY);
        if list.len() + 1 != vc.getAlleles().len() {
            return Err(Failure(3, "java.lang.IllegalStateException: Number of AS_QUAL values doesn't match the number of alternate alleles.".into()));
        }
        return list
            .into_iter()
            .map(|v| match v {
                Value::Integer(n) => Ok(n),
                Value::Null => Err(Failure(3, "java.lang.NullPointerException".into())),
                _ => parseInt(&v.to_string()),
            })
            .collect();
    }
    if vc.hasAttribute(AS_RAW_QUAL_APPROX_KEY) {
        // Java replaces the literal sequence "[]" followed by one ASCII
        // whitespace character, then splits on '|' preserving empty values.
        let raw = vc
            .getAttributeAsString(AS_RAW_QUAL_APPROX_KEY, "")
            .unwrap_or_default();
        let mut s = String::with_capacity(raw.len());
        let mut tail = raw.as_str();
        while let Some((prefix, after)) = tail.split_once("[]") {
            s.push_str(prefix);
            if matches!(
                after.as_bytes().first(),
                Some(b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
            ) {
                tail = &after[1..];
            } else {
                s.push_str("[]");
                tail = after;
            }
        }
        s.push_str(tail);
        if s.split('|').count() != vc.getAlleles().len() {
            return Err(Failure(3, "java.lang.IllegalStateException: Number of AS_QUALapprox values doesn't match the number of alleles in the variant context.".into()));
        }
        return s
            .split('|')
            .skip(1)
            .map(|v| if v.is_empty() { Ok(0) } else { parseInt(v) })
            .collect();
    }
    Ok(Vec::new())
}

pub fn getAlleleDepths(genotypes: &GenotypesContext) -> HtsResult<Option<Vec<i32>>> {
    let samples = genotypes
        .getGenotypes()
        .map_err(|e| Failure(3, e.to_string()))?;
    let Some(first) = samples.iter().find_map(|g| g.getAD()) else {
        return Ok(None);
    };
    let mut depths = vec![0_i32; first.len()];
    for g in samples {
        if !(g.isHet() || g.isHomVar()) {
            continue;
        }
        if let Some(ad) = g.getAD() {
            let refDepth = *ad.first().ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                )
            })?;
            let total = ad.iter().copied().fold(0_i32, i32::wrapping_add);
            if total.wrapping_sub(refDepth) > 1 {
                if ad.len() > depths.len() {
                    return Err(Failure(3, format!("java.lang.ArrayIndexOutOfBoundsException: Index {0} out of bounds for length {0}", depths.len())));
                }
                for (d, &n) in depths.iter_mut().zip(ad) {
                    *d = d.wrapping_add(n);
                }
            }
        }
    }
    Ok(Some(depths))
}

pub fn finalizeRawData(
    vc: &VariantContext,
    originalAttributes: &VariantAttributes,
    random: &mut dyn GaussianSource,
) -> HtsResult<Option<VariantAttributes>> {
    if !(vc.hasAttribute(AS_QUAL_KEY) || vc.hasAttribute(AS_RAW_QUAL_APPROX_KEY))
        || vc.getGenotypes().isEmpty()
    {
        return Ok(None);
    }
    let depths = if let Some(raw) = originalAttributes.get(AS_VARIANT_DEPTH_KEY) {
        let data = if matches!(raw, Value::Null) {
            String::new()
        } else {
            raw.to_string()
        };
        let fields = data.trim_end_matches('|');
        if fields.is_empty() && !data.is_empty() {
            Vec::new()
        } else {
            fields
                .split('|')
                .map(parseInt)
                .collect::<HtsResult<Vec<_>>>()?
        }
    } else if let Some(depths) = getAlleleDepths(vc.getGenotypes())? {
        depths
    } else {
        return Ok(None);
    };
    let quals = parseQualList(vc)?;
    let depth = |i: usize| {
        depths.get(i).copied().map(f64::from).ok_or_else(|| {
            Failure(
                3,
                format!(
                    "java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}",
                    depths.len()
                ),
            )
        })
    };
    let refDepth = depth(0)?;
    let mut value = String::new();
    for (i, &q) in quals.iter().enumerate() {
        if i != 0 {
            value.push(',');
        }
        let qd = f64::from(q) / (depth(i + 1)? + refDepth);
        value.push_str(&formatTwoDecimals(fixTooHighQD(qd, random)));
    }
    let mut attrs = VariantAttributes::new();
    attrs.insert(AS_QUAL_BY_DEPTH_KEY.into(), Value::String(value));
    if vc.hasAttribute(AS_RAW_QUAL_APPROX_KEY) {
        let joined = quals
            .iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(",");
        attrs.insert(AS_RAW_QUAL_APPROX_KEY.into(), Value::String(joined));
    }
    Ok(Some(attrs))
}
