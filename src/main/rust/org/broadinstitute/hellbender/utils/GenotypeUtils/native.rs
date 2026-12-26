//! GATK 4.7.0.0 diploid likelihood contributions for germline INFO annotations.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    genotype_counts::GenotypeCounts,
    math_utils_native::Log10Math,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Genotype, GenotypeLikelihoods, GenotypesContext, GenotypesContextError, VariantContext,
};
use rupicard_core::picard::util::math_util::index_of_max;

fn decodeError(e: GenotypesContextError) -> Failure {
    Failure(
        3,
        match e.getMessage() {
            Some(message) => format!("{}: {message}", e.className()),
            None => e.className().to_owned(),
        },
    )
}

pub fn isDiploidWithLikelihoods(g: &Genotype) -> bool {
    g.hasLikelihoods() && g.getPloidy() == 2
}

pub fn isCalledAndDiploidWithLikelihoodsOrWithGQ(g: &Genotype) -> bool {
    g.isCalled() && g.getPloidy() == 2 && (g.hasLikelihoods() || g.hasGQ())
}

/// ExcessHet counts called samples. InbreedingCoeff also counts uncalled
/// diploids with PL, which contribute to both annotations' genotype counts.
pub fn sampleCount(genotypes: &GenotypesContext, includeUncalled: bool) -> HtsResult<i32> {
    let samples = genotypes.iterator().map_err(decodeError)?;
    Ok(samples
        .filter(|g| {
            isCalledAndDiploidWithLikelihoodsOrWithGQ(g)
                || (includeUncalled && isDiploidWithLikelihoods(g))
        })
        .count() as i32)
}

fn likelihood(values: &[f64], index: i32) -> HtsResult<f64> {
    values.get(index as usize).copied().ok_or_else(|| {
        Failure(
            3,
            format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
        values.len()
    ),
        )
    })
}

/// None denotes a multiallelic site whose most likely diploid genotype
/// contains two non-reference alleles, including two different alternates.
fn biallelicLikelihoods(
    values: &mut [f64],
    alleleCount: i32,
    math: &Log10Math,
) -> HtsResult<Option<[f64; 3]>> {
    math.normalizeLog10(values)?;
    for x in values.iter_mut() {
        *x = (math.pow10)(*x);
    }
    if alleleCount <= 2 {
        return Ok(Some([
            likelihood(values, 0)?,
            likelihood(values, 1)?,
            likelihood(values, 2)?,
        ]));
    }

    let max = index_of_max(&*values).map_err(|e| Failure(3, e.to_string()))?;
    let pair = GenotypeLikelihoods::getAllelePair(max)
        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
    if pair.alleleIndex1 != 0 && pair.alleleIndex2 != 0 {
        return Ok(None);
    }

    // VariantContext enforces distinct alleles and reference index zero.
    // Keep the first alternate on ties, comparing the normalized values.
    let mut het = likelihood(values, 1)?;
    let mut homIndex = 2;
    for alt in 2..alleleCount {
        let [_, ab, bb] = GenotypeLikelihoods::getPLIndicesOfAlleles(0, alt);
        let p = likelihood(values, ab)?;
        if p > het {
            het = p;
            homIndex = bb;
        }
    }
    let selected = [values[0], het, likelihood(values, homIndex)?];
    // MathUtils.normalizeSumToOne allows a zero sum and divides each entry.
    let total = selected.iter().fold(0.0_f64, |sum, value| sum + value);
    if total.is_nan() || total < 0.0 {
        return Err(Failure(3, format!(
            "java.lang.IllegalArgumentException: Values in probability array sum to a negative number {}",
            rupicard_jdk::java::lang::double::toString(total)
        )));
    }
    Ok(Some(selected.map(|x| x / total)))
}

// MathUtils.fastRound uses a narrowing cast after adding a half.
fn fastRound(d: f64) -> f64 {
    f64::from(if d > 0.0 {
        (d + 0.5) as i32
    } else {
        (d - 0.5) as i32
    })
}

fn compute<const ROUND: bool, const FRACTIONAL: bool>(
    vc: &VariantContext,
    genotypes: &GenotypesContext,
    math: &Log10Math,
) -> HtsResult<(GenotypeCounts, GenotypeCounts)> {
    let mut rounded = [0.0; 3];
    let mut fractional = [0.0; 3];
    let alleleCount = vc.getNAlleles();
    for g in genotypes.iterator().map_err(decodeError)? {
        if !isDiploidWithLikelihoods(g) && !isCalledAndDiploidWithLikelihoodsOrWithGQ(g) {
            continue;
        }
        let Some(pl) = g.getPL() else {
            if !g.isHomRef() {
                return Err(Failure(
                    3,
                    format!(
                        "java.lang.IllegalStateException: Genotype has no likelihoods: {}",
                        g.toString()
                    ),
                ));
            }
            if ROUND {
                rounded[0] += 1.0;
            }
            if FRACTIONAL {
                let q = g.getGQ();
                if q == 0 {
                    for count in &mut fractional {
                        *count += 1.0 / 3.0;
                    }
                } else {
                    // QualityUtils.qualToProb(double) validates a nonnegative GQ.
                    if q < 0 {
                        return Err(Failure(
                            3,
                            format!(
                            "java.lang.IllegalArgumentException: qual must be >= 0.0 but got {}",
                            rupicard_jdk::java::lang::double::toString(f64::from(q))
                        ),
                        ));
                    }
                    let probability = 1.0 - (math.pow10)(f64::from(q) / -10.0);
                    fractional[0] += probability;
                    fractional[1] += 1.0 - probability;
                }
            }
            continue;
        };

        let projected =
            if let &[a, b, c] = pl {
                // GenotypeLikelihoods.fromPLs divides by -10.0. Keep the common
                // three-entry vector on the stack, leaving the original PL intact.
                let mut values = [a, b, c].map(|p| f64::from(p) / -10.0);
                biallelicLikelihoods(&mut values, alleleCount, math)?
            } else {
                let mut gl = GenotypeLikelihoods::fromPLs(pl);
                let values =
                    gl.getAsVectorMut()
                        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?
                        .ok_or_else(|| {
                            Failure(3,
                    "java.lang.IllegalArgumentException: Null object is not allowed here.".into()
                )
                        })?;
                biallelicLikelihoods(values, alleleCount, math)?
            };
        if let Some([r, h, a]) = projected {
            if ROUND {
                rounded[0] += fastRound(r);
                if r != h {
                    rounded[1] += fastRound(h);
                }
                if a != h {
                    rounded[2] += fastRound(a);
                }
            }
            if FRACTIONAL {
                fractional[0] += r;
                fractional[1] += h;
                fractional[2] += a;
            }
        } else {
            if ROUND {
                rounded[2] += 1.0;
            }
            if FRACTIONAL {
                fractional[2] += 1.0;
            }
        }
    }
    let counts = |[r, h, a]: [f64; 3]| GenotypeCounts::new(r, h, a);
    Ok((counts(rounded), counts(fractional)))
}

pub fn computeDiploidGenotypeCounts(
    vc: &VariantContext,
    genotypes: &GenotypesContext,
    roundContributionFromEachGenotype: bool,
    math: &Log10Math,
) -> HtsResult<GenotypeCounts> {
    if roundContributionFromEachGenotype {
        Ok(compute::<true, false>(vc, genotypes, math)?.0)
    } else {
        Ok(compute::<false, true>(vc, genotypes, math)?.1)
    }
}

/// Share normalization only when both calculations are required for the
/// same founders and GQ-only hom-ref samples have valid qualities. Returns
/// the ExcessHet triple first, then the InbreedingCoeff triple.
pub fn computeBothDiploidGenotypeCounts(
    vc: &VariantContext,
    genotypes: &GenotypesContext,
    math: &Log10Math,
) -> HtsResult<(GenotypeCounts, GenotypeCounts)> {
    compute::<true, true>(vc, genotypes, math)
}
