//! AS_InbreedingCoeff annotation for genotyped variants.
#![allow(non_snake_case)]
use crate::{
    annotation_utils_native::formatFourDecimals,
    as_inbreeding_coeff::{calculateIC, AlleleCounts, MIN_SAMPLES},
    failure::{Failure, HtsResult},
    heterozygosity_calculator_native::HeterozygosityCalculator,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

pub(crate) fn annotate(vc: &VariantContext, math: &Log10Math) -> HtsResult<Option<String>> {
    let counts = HeterozygosityCalculator::new(vc, math)?;
    let samples = counts.getSampleCount();
    if samples < MIN_SAMPLES {
        return Ok(None);
    }
    let called = vc.getCalledChrCount().map_err(|e| Failure(3, e.to_string()))?;
    let mut result = String::new();
    for i in 1..vc.getAlleles().len() {
        let alt_ac = counts.getAlleleCount(i);
        let alleles = if vc.isBiallelic() {
            AlleleCounts::Biallelic { ref_ac: counts.getAlleleCount(0), alt_ac }
        } else {
            AlleleCounts::Multiallelic { alt_ac, called_chromosomes: called }
        };
        if i > 1 {
            result.push(',');
        }
        result.push_str(&formatFourDecimals(calculateIC(alleles, counts.getHetCount(i), samples)));
    }
    Ok(Some(result))
}
