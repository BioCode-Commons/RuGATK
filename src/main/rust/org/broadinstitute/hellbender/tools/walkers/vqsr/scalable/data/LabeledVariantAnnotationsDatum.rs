//! Site or allele data, retaining original allele order and sorted annotations.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, queryname_sam::exception, simple_interval::SimpleInterval,
    variant_walker::native::user, vqsr_variant_type::VariantType,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, VariantAttribute, VariantContext};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::collections::BTreeSet;

pub(crate) struct Metadata {
    pub altAlleles: Vec<Allele>,
    pub variantType: VariantType,
    pub labels: BTreeSet<String>,
}
pub(crate) struct LabeledVariantAnnotationsDatum {
    pub interval: SimpleInterval,
    pub refAllele: Allele,
    pub metadata: Metadata,
    pub annotations: Vec<f64>,
}
impl LabeledVariantAnnotationsDatum {
    pub(crate) fn new(
        vc: &VariantContext,
        metadata: Metadata,
        names: &[String],
        alleleSpecific: bool,
    ) -> HtsResult<Self> {
        let interval =
            SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd()).map_err(user)?;
        let annotations = names
            .iter()
            .map(|name| Self::decodeAnnotation(vc, &metadata.altAlleles, name, alleleSpecific))
            .collect::<HtsResult<Vec<_>>>()?;
        Ok(Self {
            interval,
            refAllele: vc.getReference().clone(),
            metadata,
            annotations,
        })
    }

    fn decodeAnnotation(
        vc: &VariantContext,
        alts: &[Allele],
        name: &str,
        alleleSpecific: bool,
    ) -> HtsResult<f64> {
        let invalid = |why: &str| {
            user(format!("Could not extract annotation {name} from variant context: {vc}. Encountered exception: {why}"))
        };
        // A Number=A request activates per-allele mode. The release uses
        // only the AS_ prefix to decide which individual values to index.
        let value = if alleleSpecific && name.starts_with("AS_") {
            let values = vc.getAttributeAsList(name);
            if values.is_empty() {
                return Ok(f64::NAN);
            }
            let alt = &alts[0];
            let idx = vc.getAlleleIndex(alt) - 1;
            if idx < 0 {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    format!("Allele {alt} is not contained in the input VariantContext."),
                ));
            }
            let v = values.get(idx as usize).ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index: {idx}, Size: {}", values.len()),
                )
            })?;
            match v {
                VariantAttribute::String(s) => {
                    double::parseDouble(&JStr::from(s.as_str())).unwrap_or(f64::NAN)
                }
                _ => {
                    return Err(invalid(
                        "java.lang.ClassCastException: Non-string allele-specific annotation",
                    ))
                }
            }
        } else {
            match vc.getAttributeAsDouble(name, f64::NAN) {
                Ok(n) => n,
                Err(e) if e.className() == "java.lang.NumberFormatException" => f64::NAN,
                Err(e) if e.className() == "java.lang.ClassCastException" => {
                    return Err(invalid(&format!("{}: {}", e.className(), e.getMessage())))
                }
                Err(e) => return Err(exception(e.className(), e.getMessage())),
            }
        };
        Ok(if value.is_infinite() { f64::NAN } else { value })
    }
}
