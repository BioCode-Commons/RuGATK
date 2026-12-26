//! GenotypeGVCFs strand bias from the per-sample SB values.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_vcf_constants::STRAND_BIAS_BY_SAMPLE_KEY,
    reference_confidence_variant_context_merger_native::parseDepth,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypesContext, VariantAttribute as Value};

#[derive(Clone, Copy, Default)]
pub struct StrandTables {
    pub fisher: [i32; 4],
    pub odds: [i32; 4],
}

fn unexpected() -> Failure {
    Failure(
        3,
        "org.broadinstitute.hellbender.exceptions.GATKException: Unexpected SB type".into(),
    )
}

fn encodeSBBS(value: &Value) -> HtsResult<[i32; 4]> {
    let mut result = [0; 4];
    match value {
        Value::String(s) => {
            // StringTokenizer ignores empty tokens and reads just four.
            let mut fields = s.split(',').filter(|s| !s.is_empty());
            for dest in &mut result {
                let field = fields.next()
                    .ok_or_else(|| Failure(3, "java.util.NoSuchElementException".into()))?;
                *dest = parseDepth(field)?;
            }
        }
        Value::List(items) => {
            let strings = match items.first() {
                Some(Value::String(_)) => true,
                Some(Value::Integer(_)) => false,
                None => return Err(Failure(3,
                    "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0".into())),
                _ => return Err(unexpected()),
            };
            for (i, item) in items.iter().enumerate() {
                let x = match item {
                    Value::Integer(n) => *n,
                    Value::String(s) if strings => parseDepth(s)?,
                    Value::Null => return Err(Failure(3, "java.lang.NullPointerException".into())),
                    other if strings => parseDepth(&other.to_string())?,
                    _ => return Err(Failure(3, "java.lang.ClassCastException".into())),
                };
                if let Some(dest) = result.get_mut(i) {
                    *dest = x;
                } else if !strings {
                    break;
                }
            }
            if items.len() > result.len() {
                return Err(Failure(3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index 4 out of bounds for length 4".into()));
            }
        }
        Value::Null => return Err(Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because the return value of ",
            "\"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null"
        ).into())),
        _ => return Err(unexpected()),
    }
    Ok(result)
}

/// FS and SOR read the same samples. Decode each SB once and preserve
/// both strict thresholds. No SB data is distinct from an all-zero table.
pub fn getTableFromSamples(genotypes: &GenotypesContext) -> HtsResult<Option<StrandTables>> {
    let mut tables = StrandTables::default();
    let mut found = false;
    for g in genotypes
        .iterator()
        .map_err(|e| Failure(3, e.to_string()))?
    {
        let Some(data) = g.withExtendedAttribute(STRAND_BIAS_BY_SAMPLE_KEY, |sb| {
            sb.map(encodeSBBS).transpose()
        })?
        else {
            continue;
        };
        found = true;
        let total = data.into_iter().fold(0i32, i32::wrapping_add);
        if total > 0 {
            for (dst, x) in tables.odds.iter_mut().zip(data) {
                *dst = dst.wrapping_add(x);
            }
        }
        if total > 2 {
            for (dst, x) in tables.fisher.iter_mut().zip(data) {
                *dst = dst.wrapping_add(x);
            }
        }
    }
    Ok(found.then_some(tables))
}
