//! ReblockGVCF's allele-dependent FORMAT fields. The common subsetting
//! code owns genotype assignment, PL projection, GQ, AD and SAC.
#![allow(non_snake_case)]
use super::native_genotypes::{element, error};
use crate::{
    allele_subsetting_utils::native,
    failure::HtsResult,
    gatk_vcf_constants::{
        ALLELE_FRACTION_KEY, F1R2_KEY, F2R1_KEY, GENOTYPE_PRIOR_KEY,
        PHRED_SCALED_POSTERIORS_KEY, STRAND_COUNT_BY_SAMPLE_KEY,
    },
    genotype_assignment_method::GenotypeAssignmentMethod,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeBuilder, GenotypesContext, VariantAttribute as Value, VariantContext,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::sync::atomic::{AtomicBool, Ordering};

fn getNewAlleleBasedReadCountAnnotation(
    original: &Value, indices: &[usize], nonRef: Option<usize>,
) -> HtsResult<Value> {
    let text = match original {
        Value::String(s) => s.as_str(),
        Value::Missing => ".",
        Value::Null => return Err(error("java.lang.NullPointerException")),
        other => {
            let class = match other {
                Value::Integer(_) => "java.lang.Integer",
                Value::Long(_) => "java.lang.Long",
                Value::Float(_) => "java.lang.Float",
                Value::Double(_) => "java.lang.Double",
                Value::Boolean(_) => "java.lang.Boolean",
                Value::Character(_) => "java.lang.Character",
                Value::Allele(_) => "htsjdk.variant.variantcontext.SimpleAllele",
                Value::Likelihoods(_) => "htsjdk.variant.variantcontext.GenotypeLikelihoods",
                _ => "java.util.ArrayList",
            };
            return Err(error(format!(
                "java.lang.ClassCastException: class {class} cannot be cast to class java.lang.String ({class} and java.lang.String are in module java.base of loader 'bootstrap')"
            )));
        }
    };
    // String.split(",") discards trailing empty strings, except when no
    // match exists. Parse even the entries that are about to be discarded.
    let trimmed = text.trim_end_matches(',');
    let mut old = Vec::new();
    if !trimmed.is_empty() || text.is_empty() {
        for field in trimmed.split(',') {
            old.push(parseInt(&JStr::from(field)).map_err(error)?);
        }
    }
    let mut counts = indices.iter().map(|&i| element(&old, i)).collect::<HtsResult<Vec<_>>>()?;
    if let Some(i) = nonRef { counts[i] = 0; }
    Ok(Value::Integers(counts))
}

fn alleleFractions(ad: &[i32]) -> HtsResult<Value> {
    // Preserve MathUtils.normalizeSumToOne's addition order, including a
    // zero sum producing NaN. The reference contributes to the denominator.
    let sum = ad.iter().fold(0.0, |s, &v| s + f64::from(v));
    if sum < 0.0 {
        return Err(error(format!(
            "java.lang.IllegalArgumentException: Values in probability array sum to a negative number {}",
            double::toString(sum)
        )));
    }
    Ok(Value::Doubles(ad.iter().skip(1).map(|&v| f64::from(v) / sum).collect()))
}

pub(super) fn subsetAlleles(
    variant: &VariantContext, defaultPloidy: i32, keep: &[Allele], indices: &[usize],
    alleleBasedLengthAnnots: &[String],
) -> HtsResult<GenotypesContext> {
    let original = variant.getGenotypes();
    let mut result = native::subsetAlleles(
        original, defaultPloidy, variant.getAlleles(), keep,
        GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN,
    )?;
    if alleleBasedLengthAnnots.is_empty() { return Ok(result); }
    let nonRef = keep.iter().position(|a| *a == Allele::NON_REF_ALLELE);
    static WARNED: AtomicBool = AtomicBool::new(false);
    for (sample, g) in original.iterator().map_err(error)?.enumerate() {
        let sample = sample as i32;
        let subset = result.get(sample).map_err(error)?;
        let mut changed = None;
        let mut removed = Vec::new();
        for key in alleleBasedLengthAnnots {
            // PP, GP and PG were removed before visiting the attribute
            // list. SAC is always reinserted by the common projection.
            let name = key.as_str();
            if matches!(name, PHRED_SCALED_POSTERIORS_KEY | "GP" | GENOTYPE_PRIOR_KEY)
                || !g.hasExtendedAttribute(name)
            {
                continue;
            }
            if name == STRAND_COUNT_BY_SAMPLE_KEY {
                removed.push(name);
                continue;
            }
            let update = match name {
                F1R2_KEY | F2R1_KEY => {
                    let counts = g.withExtendedAttribute(name, |old| {
                        getNewAlleleBasedReadCountAnnotation(
                            old.ok_or_else(|| error("java.lang.NullPointerException"))?, indices, nonRef,
                        )
                    })?;
                    // makeGenotypeCall can remove every attribute on
                    // no-data genotypes after the original projection.
                    if !subset.hasExtendedAttribute(name) { continue; }
                    Some(counts)
                }
                ALLELE_FRACTION_KEY if g.hasAD() && subset.hasAD() => {
                    Some(alleleFractions(subset.getAD().unwrap_or_default())?)
                }
                _ => {
                    removed.push(name);
                    None
                }
            };
            let attributes = changed.get_or_insert_with(|| subset.getExtendedAttributes());
            if let Some(value) = update {
                attributes.insert(key.clone(), value);
            } else {
                attributes.remove(name);
            }
        }
        if !removed.is_empty() && !WARNED.swap(true, Ordering::Relaxed) {
            eprintln!("The following attributes have been removed at sites where alleles were subset: {}", removed.join(","));
        }
        if let Some(attributes) = changed {
            let updated = GenotypeBuilder::fromGenotypeWithAttributes(subset, attributes).make();
            result.set(sample, updated).map_err(error)?;
        }
    }
    Ok(result)
}
