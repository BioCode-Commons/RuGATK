//! VCF FORMAT header keys in the order declared by OrientationBiasReadCounts.
use crate::gatk_vcf_constants::{F1R2_KEY, F2R1_KEY};

pub(crate) const NAME: &str = "OrientationBiasReadCounts";

pub(crate) const fn getKeyNames() -> &'static [&'static str] {
    &[F1R2_KEY, F2R1_KEY]
}

use crate::{
    allele_likelihoods_native::{bestAllelesBreakingTies, MarginalizedEvidence},
    base_quality_rank_sum_test::fromRead,
    failure::HtsResult,
    likelihood_matrix::LikelihoodMatrix,
    read_utils_native::isF2R1,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    GenotypeBuilder, VariantAttribute, VariantContext,
};

/// Fragments have one orientation. Use the first read for both quality gates,
/// including when the other mate has a higher base quality.
pub(crate) fn annotate(
    vc: &VariantContext,
    fragments: &MarginalizedEvidence<'_, '_>,
    gb: &mut GenotypeBuilder,
) -> HtsResult<()> {
    let count = vc.getAlleles().len();
    let mut f1r2 = vec![0_i32; count];
    let mut f2r1 = vec![0_i32; count];
    let rows = fragments
        .rows()
        .iter()
        .map(Vec::as_slice)
        .collect::<Vec<_>>();
    let matrix = LikelihoodMatrix::new(
        &rows,
        i32::try_from(fragments.evidence().len()).map_err(internal)?,
    )
    .map_err(internal)?;
    let reference = vc.getAlleles().iter().position(|a| a.isReference());
    let best = bestAllelesBreakingTies(matrix, reference, fragments.isNaturalLog);
    for (ba, fragment) in best.zip(fragments.evidence()) {
        if !ba.isInformative() {
            continue;
        }
        let r = fragment.getReads()[0];
        if matches!(r.getMappingQuality(), 0 | 255) || fromRead(r, vc)?.unwrap_or(0.0) < 20.0 {
            continue;
        }
        let slot = ba
            .allele
            .ok_or_else(|| internal("Missing informative allele"))?;
        let counts = if isF2R1(r) { &mut f2r1 } else { &mut f1r2 };
        counts[slot] = counts[slot].wrapping_add(1);
    }
    for (key, counts) in [(F1R2_KEY, f1r2), (F2R1_KEY, f2r1)] {
        gb.attribute(key, VariantAttribute::Integers(counts))
            .map_err(internal)?;
    }
    Ok(())
}
