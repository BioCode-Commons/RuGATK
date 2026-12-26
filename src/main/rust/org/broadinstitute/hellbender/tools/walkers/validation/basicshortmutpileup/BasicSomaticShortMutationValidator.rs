//! Discovery genotype prerequisites and the validation judgment inputs.
#![allow(non_snake_case)]
use crate::{
    basic_validation_result::BasicValidationResult,
    command_line_program_native::infoEnabled,
    failure::HtsResult,
    gatk_variant_context_utils_native::pileup::{isComplexIndel, typeOfVariant, Type},
    power_calculation_utils::*,
    queryname_sam::exception,
    read_pileup::variant::Element,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, Genotype, VariantContext};

pub(crate) fn isAbleToValidateGenotype(
    gt: &Genotype,
    reference: &Allele,
    skipReason: &mut Option<String>,
) -> HtsResult<bool> {
    let alleles = gt.getAlleles();
    let diploid = alleles.len() == 2;
    // Java evaluates both calls to getAllele before checking isDiploid.
    let allele = |idx: usize| {
        alleles.get(idx).ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                format!("Index {idx} out of bounds for length {}", alleles.len()),
            )
        })
    };
    let (a, b) = (allele(0)?, allele(1)?);
    let startsWithRef = a == reference;
    let validType = matches!(typeOfVariant(a, b)?, Type::Snp | Type::Mnp | Type::Indel)
        && !isComplexIndel(a, b);
    let hasAD = gt.getAD().is_some_and(|ad| ad.len() == 2);
    let valid = diploid && startsWithRef && validType && hasAD && !reference.isSymbolic();
    if !valid && infoEnabled() {
        *skipReason=Some(format!("INFO  BasicSomaticShortMutationValidator - Cannot validate genotype: {gt}  ploidy2: {diploid}  genotypeHasReferenceAllele: {startsWithRef}   validatableVariant: {validType}  hasCompleteAD field: {hasAD}  isNonSymbolicReference: {}",!reference.isSymbolic()));
    }
    Ok(valid)
}

/// Called after isAbleToValidateGenotype has accepted this immutable genotype.
pub(crate) fn calculateBasicValidationResult(
    vc: &VariantContext,
    gt: &Genotype,
    normal: &[Element<'_>],
    valAlt: i32,
    valTotal: i32,
    minBQ: i32,
) -> HtsResult<Option<BasicValidationResult>> {
    let reference = vc.getReference();
    let alt = &gt.getAlleles()[1];
    let maxRatio = calculateMaxAltRatio(normal, reference, minBQ)?;
    let Some(&[dr, da]) = gt.getAD() else {
        return Ok(None);
    };
    let total = dr.wrapping_add(da);
    if maxRatio.is_nan() || total == 0 {
        return Ok(None);
    }
    let min = calculateMinCountForSignal(valTotal, maxRatio)?;
    let power = calculatePower(valTotal, da, total, min)?;
    let num = calculateNumReadsSupportingAllele(normal, reference, alt, minBQ)?;
    let mut names = vc
        .getFilters()
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    names.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    let mut filters = names.join(";");
    filters.push_str(gt.getFilters().unwrap_or_default());
    Ok(Some(BasicValidationResult {
        contig: vc.getContig().to_owned(),
        start: vc.getStart(),
        end: vc.getEnd(),
        reference: reference.getBaseString(),
        alternate: alt.getBaseString(),
        discoveryAltCount: da,
        discoveryRefCount: dr,
        validationAltCount: valAlt,
        validationRefCount: valTotal.wrapping_sub(valAlt),
        minValidationReadCount: min,
        power,
        isOutOfNoiseFloor: valAlt >= min,
        isEnoughValidationReads: valAlt >= 2,
        filters,
        numAltSupportingReadsInNormal: num,
    }))
}
