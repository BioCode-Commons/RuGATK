//! GenotypingEngine call annotations, GATK 4.7.0.0.
#![allow(non_snake_case)]

use crate::{
    af_calculation_result_native::AFCalculationResult,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        AS_QUAL_KEY, MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY,
        NUMBER_OF_DISCOVERED_ALLELES_KEY,
    },
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypesContext, VariantAttribute, VariantAttributes, VariantContext,
    VariantContextBuilder,
};
use rupicard_jdk::java::lang::math::{min_f64, round_f64};

fn alleleQual(log10Absent: f64) -> VariantAttribute {
    // (int) Math.round(double) narrows a long. Math.round(Integer) then
    // selects the float overload. The converted value is already integral,
    // but the float conversion can lose precision above 2^24.
    let q = round_f64(log10Absent * -10.0) as i32;
    VariantAttribute::Integer((q as f32) as i32)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn composeCallAttributes(
    builder: &mut VariantContextBuilder,
    vc: &VariantContext,
    alleleCountsofMLE: Vec<i32>,
    af: &AFCalculationResult<'_>,
    allAllelesToUse: &[Allele],
    genotypes: &GenotypesContext,
    doAlleleSpecificCalcs: bool,
    annotateDiscovered: bool,
) -> HtsResult<()> {
    let mut attributes = if alleleCountsofMLE.is_empty() {
        VariantAttributes::new()
    } else {
        let frequencies = calculateMLEAlleleFrequencies(&alleleCountsofMLE, genotypes)?;
        let ac = VariantAttribute::List(
            alleleCountsofMLE
                .into_iter()
                .map(VariantAttribute::Integer)
                .collect(),
        );
        let afs = VariantAttribute::List(frequencies);
        if !doAlleleSpecificCalcs && !annotateDiscovered {
            // MLEAC precedes MLEAF in both the two-key map and a fresh
            // builder. Move both lists directly to avoid a deep map copy.
            builder
                .attributes(None::<&VariantAttributes>)
                .attribute(MLE_ALLELE_COUNT_KEY, ac)
                .attribute(MLE_ALLELE_FREQUENCY_KEY, afs);
            return Ok(());
        }
        let mut map = VariantAttributes::with_capacity(
            2 + usize::from(doAlleleSpecificCalcs) + usize::from(annotateDiscovered),
        );
        map.insert(MLE_ALLELE_COUNT_KEY.into(), ac);
        map.insert(MLE_ALLELE_FREQUENCY_KEY.into(), afs);
        map
    };

    if doAlleleSpecificCalcs {
        // Select the branch using the AF input, even when the output was
        // reduced to a single alternate or just the reference.
        let quals = if af.getAllelesUsedInGenotyping().len() > 2 {
            let mut quals = Vec::with_capacity(allAllelesToUse.len().saturating_sub(1));
            for a in allAllelesToUse {
                if a.isNonReference() {
                    quals.push(alleleQual(af.getLog10PosteriorOfAlleleAbsent(a)?));
                }
            }
            quals
        } else {
            vec![alleleQual(af.log10ProbOnlyRefAlleleExists())]
        };
        attributes.insert(AS_QUAL_KEY.into(), VariantAttribute::List(quals));
    }
    if annotateDiscovered {
        attributes.insert(
            NUMBER_OF_DISCOVERED_ALLELES_KEY.into(),
            VariantAttribute::Integer(vc.getAlternateAlleles().len() as i32),
        );
    }
    // With optional fields the builder's bulk map size affects INFO order.
    builder.attributesOwned(attributes);
    Ok(())
}

fn calculateMLEAlleleFrequencies(
    alleleCountsofMLE: &[i32],
    genotypes: &GenotypesContext,
) -> HtsResult<Vec<VariantAttribute>> {
    let calls = genotypes.iterator().map_err(|e| {
        Failure(
            3,
            match e.getMessage() {
                Some(message) => format!("{}: {message}", e.className()),
                None => e.className().to_owned(),
            },
        )
    })?;
    // A partial call contributes its called alleles to AN.
    let mut AN = 0_i64;
    for g in calls {
        for allele in g.getAlleles() {
            if allele.isCalled() {
                AN = AN.wrapping_add(1);
            }
        }
    }
    // Java division and Math.min preserve NaN for 0/0 and cap positive/0.
    let denominator = AN as f64;
    Ok(alleleCountsofMLE
        .iter()
        .map(|&ac| VariantAttribute::Double(min_f64(1.0, f64::from(ac) / denominator)))
        .collect())
}
