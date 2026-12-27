//! Funcotator MAF count fields, computed once per alternate allele.
//! A missing AD is different from a present AD with a zero count.
use super::{tn_pair::TumorNormalPair, user, HtsResult};
use crate::variant_walker_base_native::internal;
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub(super) const COUNT_FIELD_NAMES: [&str; 7] = [
    "Match_Norm_Seq_Allele1",
    "Match_Norm_Seq_Allele2",
    "t_alt_count",
    "t_ref_count",
    "n_alt_count",
    "n_ref_count",
    "tumor_f",
];

fn createEmptyCountFields() -> [String; 7] {
    std::array::from_fn(|i| {
        if i < 2 {
            crate::funcotate_segments::shared::UNKNOWN_VALUE_STRING.into()
        } else {
            String::new()
        }
    })
}
pub(super) fn createCustomMafCountFields(
    variant: &VariantContext,
    pairs: &[TumorNormalPair],
    index: usize,
) -> HtsResult<[String; 7]> {
    let mut counts = createEmptyCountFields();
    let Some(pair) = pairs.first() else {
        return Ok(counts);
    };
    let alts = variant.getAlternateAlleles();
    let alt = &alts[index];
    let reference = variant.getReference();
    let tumor = variant.getGenotype(pair.getTumor()).map_err(internal)?;
    let normal = variant.getGenotype(pair.getNormal()).map_err(internal)?;
    for (offset, genotype) in [(2, tumor), (4, normal)] {
        if let Some(depth) = genotype.and_then(|gt| gt.getAD()) {
            if offset == 2 && depth.len() < 2 {
                return Err(user(format!("Allelic Depth (AD field) for Variant[{}:{}_{}->{}] Does not contain both a REF and an ALT value (only one value is present)!",variant.getContig(),variant.getStart(),reference,alts[0])));
            }
            let alt_depth = depth.get(index + 1).ok_or_else(|| {
                super::exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "Index {} out of bounds for length {}",
                        index + 1,
                        depth.len()
                    ),
                )
            })?;
            counts[offset] = alt_depth.to_string();
            counts[offset + 1] = depth[0].to_string();
        }
    }
    if let Some(af) = tumor.and_then(|gt| gt.getAnyAttribute("AF")) {
        let raw = af.to_string();
        let mut values = raw.split(',').filter(|s| !s.is_empty());
        counts[6] = values
            .nth(index)
            .ok_or_else(|| {
                let count = raw.split(',').filter(|s| !s.is_empty()).count();
                super::exception(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {count}"),
                )
            })?
            .to_owned()
    }
    if let Some(gt) = normal.filter(|gt| gt.getAlleles().len() >= 2) {
        let r = reference.getBaseString();
        let a = alt.getBaseString();
        let insertion = variant.isIndel() && r.len() < a.len();
        let deletion = variant.isIndel() && r.len() > a.len();
        for (out, allele) in counts[..2].iter_mut().zip(gt.getAlleles()) {
            let text = allele.getBaseString();
            *out = if deletion {
                "-".to_owned()
            } else if insertion && text == r {
                a.strip_prefix(&r).unwrap_or(&a).to_owned()
            } else {
                text
            };
        }
    }
    Ok(counts)
}

pub(super) const MAF_DBSNP_VAL_STATUS_FIELD: &str = "custom_dbsnp_val_status";

const DBSNP_VALIDATION_VALUE_MAP: [(&str, &str); 8] = [
    ("dbSNP_VLD", "byFrequency"),
    ("dbSNP_KGVAL", "by1000genomes"),
    ("dbSNP_KGPROD", "by1000genomes"),
    ("dbSNP_KGPilot1", "by1000genomes"),
    ("dbSNP_KGPilot123", "by1000genomes"),
    ("dbSNP_KGPilot3", "by1000genomes"),
    ("dbSNP_KGPhase1", "by1000genomes"),
    ("dbSNP_KGPhase3", "by1000genomes"),
];

use crate::funcotate_segments::variant::funcotation::Funcotation;
pub(super) fn createCustomMafDbSnpFields(row: &impl Funcotation) -> Option<&'static str> {
    row.getDataSourceName()
        .starts_with(super::constants::DBSNP_DS_NAME)
        .then(|| createDbSnpCustomFuncotation(row))
}

fn createDbSnpCustomFuncotation(row: &impl Funcotation) -> &'static str {
    // Multiple matching dbSNP records are joined with a delimiter by the VCF
    // source. GATK tests for a substring, not equality with a single flag.
    let mut freq = false;
    let mut kg = false;
    for (field, label) in DBSNP_VALIDATION_VALUE_MAP {
        if row
            .getFieldOrDefault(field, "")
            .as_bytes()
            .windows(4)
            .any(|x| x.eq_ignore_ascii_case(b"true"))
        {
            if label == "byFrequency" {
                freq = true;
            } else {
                kg = true;
                break;
            }
        }
    }
    match (freq, kg) {
        (true, true) => "byFrequency;by1000genomes",
        (true, false) => "byFrequency",
        (false, true) => "by1000genomes",
        (false, false) => "",
    }
}
