//! Event and VariantContext overloads of TandemRepeat.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult, haplotype_event_native::Event, queryname_sam::exception,
    tandem_utils::getNumTandemRepeatUnitsForBases,
};

/// The original reference context includes the leading match base. Exclude
/// this base both from the reference suffix and the two event alleles.
pub fn getNumTandemRepeatUnits(
    refBases: &[u8],
    windowStart: i32,
    event: &Event,
) -> HtsResult<Option<([i32; 2], Vec<u8>)>> {
    let startIndex = event.getStart().wrapping_add(1).wrapping_sub(windowStart);
    let remaining = refBases.get(startIndex as usize..).ok_or_else(|| {
        if startIndex < 0 {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: source index {startIndex} out of bounds for byte[{}]",
                    refBases.len()
                ),
            )
        } else {
            exception(
                "java.lang.IllegalArgumentException",
                format!("{startIndex} > {}", refBases.len()),
            )
        }
    })?;
    if event.refAllele().length() == event.altAllele().length() {
        return Ok(None);
    }
    fn withoutPad(bases: &[u8]) -> HtsResult<&[u8]> {
        bases
            .get(1..)
            .ok_or_else(|| exception("java.lang.IllegalArgumentException", "1 > 0"))
    }
    let reference = withoutPad(event.refAllele().getBases())?;
    let alternate = withoutPad(event.altAllele().getBases())?;
    let (lengths, unit) = getNumTandemRepeatUnitsForBases(reference, alternate, remaining);
    Ok((!lengths.contains(&0)).then_some((lengths, unit)))
}

use crate::{
    failure::Failure,
    gatk_vcf_constants::{REPEATS_PER_ALLELE_KEY, REPEAT_UNIT_KEY, STR_PRESENT_KEY},
    reference_context_native::ReferenceContext,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    VariantAttribute, VariantContext, VariantContextBuilder,
};

/// Annotate using the caller's reference context.
#[cfg(feature = "gkl-bgzf")]
pub(crate) fn annotate(
    reference: &mut ReferenceContext,
    locus: (i32, i32),
    vc: VariantContext,
) -> HtsResult<VariantContext> {
    let start = (locus.0 - 10).max(1);
    annotateWindow(reference, start, locus.1.saturating_add(10), vc)
}

/// The somatic caller supplies the padded assembly window directly.
pub(crate) fn annotateWindow(
    reference: &mut ReferenceContext,
    start: i32,
    end: i32,
    vc: VariantContext,
) -> HtsResult<VariantContext> {
    if !vc.isIndel() {
        return Ok(vc);
    }
    let bases = reference.getBases(vc.getContig(), start, end)?;
    // The common first base is not part of the repeat unit.
    let index = (vc.getStart() + 1 - start) as usize;
    let remaining = bases.get(index..).ok_or_else(|| {
        Failure(
            3,
            format!(
                "java.lang.IllegalArgumentException: {index} > {}",
                bases.len()
            ),
        )
    })?;
    let Some((counts, unit)) = crate::tandem_utils::getNumTandemRepeatUnits(&vc, remaining)? else {
        return Ok(vc);
    };
    let mut builder = VariantContextBuilder::fromVariant(&vc);
    builder.attribute(STR_PRESENT_KEY, true);
    builder.attribute(REPEAT_UNIT_KEY, String::from_utf8_lossy(&unit).into_owned());
    builder.attribute(
        REPEATS_PER_ALLELE_KEY,
        VariantAttribute::List(counts.into_iter().map(VariantAttribute::Integer).collect()),
    );
    builder.makeOwned().map_err(|e| Failure(3, e.to_string()))
}
