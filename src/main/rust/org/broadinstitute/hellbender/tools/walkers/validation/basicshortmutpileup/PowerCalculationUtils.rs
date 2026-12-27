//! GATK 4.7.0.0 probability of validating a discovery allele.
#![allow(non_snake_case)]
use crate::{
    beta_binomial_distribution_native::BetaBinomialDistribution,
    failure::HtsResult,
    gatk_variant_context_utils_native::pileup::{chooseAlleleForRead, doesReadContainAllele},
    read_pileup::variant::Element,
    trilean::Trilean,
    variant_walker_base_native::internal,
};
use commons_math::special::regularized_beta_35;
use ruhtsjdk::htsjdk::variant::variantcontext::Allele;

pub(crate) fn calculatePower(
    n: i32,
    discoveryAlt: i32,
    discoveryTotal: i32,
    minCount: i32,
) -> HtsResult<f64> {
    let dist = BetaBinomialDistribution::new(
        f64::from(discoveryAlt.wrapping_add(1)),
        f64::from(discoveryTotal.wrapping_sub(discoveryAlt).wrapping_add(1)),
    )?;
    Ok(1.0 - dist.cumulativeProbability(n, minCount - 1)?)
}

pub(crate) fn calculateMinCountForSignal(n: i32, ratio: f64) -> HtsResult<i32> {
    // BinomialDistribution.inverseCumulativeProbability(0.99). The runtime
    // uses Commons Math 3.5 for the underlying incomplete beta function.
    let mut lower = if ratio < 1. { -1 } else { n - 1 };
    let mut upper = if ratio > 0. { n } else { 0 };
    while lower + 1 < upper {
        let k = ((i64::from(lower) + i64::from(upper)) / 2) as i32;
        let cdf =
            1.0 - regularized_beta_35(ratio, (k + 1) as u32, (n - k) as u32).map_err(internal)?;
        if cdf >= 0.99 {
            upper = k;
        } else {
            lower = k;
        }
    }
    Ok(upper.max(2))
}

pub(crate) fn calculateMaxAltRatio(
    pileup: &[Element<'_>],
    reference: &Allele,
    minBQ: i32,
) -> HtsResult<f64> {
    let (mut alt, mut matching) = (0i64, 0i64);
    for pe in pileup {
        if pe.isDeletion || i32::from(pe.getQual()?) < minBQ {
            continue;
        }
        // Trilean.UNKNOWN (short read) is excluded unless followed by an indel.
        if pe.beforeDeletion || pe.beforeInsertion {
            alt += 1;
        } else {
            match doesReadContainAllele(pe, reference) {
                Trilean::TRUE => matching += 1,
                Trilean::FALSE => alt += 1,
                Trilean::UNKNOWN => {}
            }
        }
    }
    Ok(if alt + matching == 0 {
        0.
    } else {
        alt as f64 / (matching as f64 + alt as f64)
    })
}

pub(crate) fn calculateNumReadsSupportingAllele(
    pileup: &[Element<'_>],
    reference: &Allele,
    alt: &Allele,
    minBQ: i32,
) -> HtsResult<i64> {
    let mut n = 0;
    for pe in pileup {
        if !pe.isDeletion
            && i32::from(pe.getQual()?) >= minBQ
            && chooseAlleleForRead(pe, reference, std::slice::from_ref(alt), minBQ)? == Some(alt)
        {
            n += 1;
        }
    }
    Ok(n)
}
