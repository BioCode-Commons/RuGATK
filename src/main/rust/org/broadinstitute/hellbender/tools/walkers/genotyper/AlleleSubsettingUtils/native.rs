//! AlleleSubsettingUtils.subsetAlleles with an empty alleleBasedLengthAnnots
//! list. Only posterior assignment consults the genotype prior calculator.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::makeGenotypeCall,
    gatk_vcf_constants::{
        GENOTYPE_PRIOR_KEY, PHRED_SCALED_POSTERIORS_KEY, STRAND_COUNT_BY_SAMPLE_KEY,
    },
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_index_calculator::native::{genotypeCount, newToOldGenotypeMap},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, GenotypeBuilder, GenotypeLikelihoods, GenotypesContext, VariantAttribute,
};
use rupicard_jdk::java::lang::{integer, j_str::JStr};

pub(super) struct Projection {
    ploidy: i32,
    expected: usize,
    pub(super) indices: Vec<i32>,
}

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

pub(super) fn subsettedPLIndices(ploidy: i32, n: i32, keep: &[i32]) -> HtsResult<Projection> {
    let size = GenotypeLikelihoods::numLikelihoods(keep.len() as i32, ploidy).map_err(error)?;
    // Preserve validation of the original space, but enumerate only the
    // retained genotypes. The allele map is injective on VariantContext alleles.
    genotypeCount(ploidy, n).map_err(error)?;
    let indices = newToOldGenotypeMap(ploidy, keep).map_err(error)?;
    if indices.len() != size as usize {
        return Err(error("inconsistent subset genotype count"));
    }
    let expected = GenotypeLikelihoods::numLikelihoods(n, ploidy).map_err(error)? as usize;
    Ok(Projection {
        ploidy,
        expected,
        indices,
    })
}

fn array(values: &[i32], index: usize) -> HtsResult<i32> {
    values.get(index).copied().ok_or_else(|| {
        error(format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
            values.len()
        ))
    })
}

fn subsetSACAlleles(
    value: VariantAttribute,
    original: &[Allele],
    keep: &[Allele],
) -> HtsResult<Vec<i32>> {
    let old = match value {
        VariantAttribute::Integers(v) => v,
        VariantAttribute::String(s) => {
            let fields = s.trim_end_matches(',');
            if fields.is_empty() && !s.is_empty() {
                Vec::new()
            } else {
                fields
                    .split(',')
                    .map(|v| {
                        v.parse::<i32>()
                            .or_else(|_| integer::parseInt(&JStr::from(v)).map_err(error))
                    })
                    .collect::<HtsResult<Vec<_>>>()?
            }
        }
        _ => return Err(error("Unexpected SAC type")),
    };
    if original.len() == keep.len() {
        return Ok(old);
    }
    // Unlike AD, SAC follows the original order.
    let mut sac = Vec::with_capacity(2 * keep.len());
    for (i, allele) in original.iter().enumerate() {
        if keep.contains(allele) {
            sac.push(array(&old, 2 * i)?);
            sac.push(array(&old, 2 * i + 1)?);
        }
    }
    Ok(sac)
}

/// Biallelic split overload with a single retained alternate.
#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub(crate) fn addInfoFieldAnnotations(
    vc: &ruhtsjdk::htsjdk::variant::variantcontext::VariantContext,
    builder: &mut ruhtsjdk::htsjdk::variant::variantcontext::VariantContextBuilder,
    alt: usize,
    keepOriginalChrCounts: bool,
) -> HtsResult<()> {
    use crate::gatk_vcf_constants::{ORIGINAL_AC_KEY, ORIGINAL_AF_KEY, ORIGINAL_AN_KEY};
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantContextUtils;
    if keepOriginalChrCounts {
        for (key, destination) in [("AC", ORIGINAL_AC_KEY), ("AF", ORIGINAL_AF_KEY)] {
            if vc.hasAttribute(key) {
                let values = vc.getAttributeAsList(key);
                let selected = values.get(alt).ok_or_else(|| error(format!(
                    "java.lang.IndexOutOfBoundsException: Index {alt} out of bounds for length {}",
                    values.len()
                )))?;
                builder.attribute(destination, selected.clone());
            }
        }
        if let Some(value) = vc.getAttribute("AN") {
            builder.attribute(ORIGINAL_AN_KEY, value.clone());
        }
    }
    // This precedes the genotype projection in the GATK caller.
    VariantContextUtils::calculateChromosomeCountsForBuilder(builder, true).map_err(error)
}

#[cfg(all(feature="jvm-free",not(feature="htsjdk-jni")))]
pub(crate) fn subsetSomaticAlleles(
    outputHeader:&ruhtsjdk::htsjdk::variant::vcf::VCFHeader,
    originalGs:&GenotypesContext, allelesToKeep:&[Allele], relevantIndices:&[i32],
)->HtsResult<GenotypesContext>{
    use crate::{
        allele_subsetting_utils::generateAD,
        reference_confidence_variant_context_merger_native::generateAnnotationValueVector,
        variant_context_getters_native::attributeToList,
    };
    let mut genotypes=GenotypesContext::withCapacity(originalGs.size()).map_err(error)?;
    for g in originalGs.iterator().map_err(error)? {
        let mut gb=GenotypeBuilder::fromGenotype(g);
        let alleles=g.getAlleles().iter().map(|a|{
            if allelesToKeep.contains(a){a.clone()}else{Allele::NO_CALL}
        }).collect::<Vec<_>>();
        gb.noAttributes().alleles(alleles);
        let depths=g.getAD().ok_or_else(||error("java.lang.NullPointerException: Cannot read the array length because \"array\" is null"))?;
        gb.AD(generateAD(depths,relevantIndices).map_err(error)?);
        for (key,value) in g.getExtendedAttributes() {
            let line=outputHeader.getFormatHeaderLine(&key).ok_or_else(||error(
                "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()\" because \"headerLine\" is null"
            ))?;
            let remapped=generateAnnotationValueVector(line.getCountType(),attributeToList(value),relevantIndices)?;
            gb.attribute(key,VariantAttribute::List(remapped)).map_err(error)?;
        }
        genotypes.add(gb.make()).map_err(error)?;
    }
    Ok(genotypes)
}

pub fn subsetAlleles(
    originalGs: &GenotypesContext,
    defaultPloidy: i32,
    originalAlleles: &[Allele],
    allelesToKeep: &[Allele],
    assignmentMethod: GenotypeAssignmentMethod,
) -> HtsResult<GenotypesContext> {
    projectAlleles(originalGs, defaultPloidy, originalAlleles, allelesToKeep, |gb, gl, best, gq, g| {
        makeGenotypeCall(gb, assignmentMethod, gl, best, gq, allelesToKeep, g)
    })
}

#[cfg(feature = "jvm-free")]
pub fn subsetAllelesWithPriors(
    originalGs: &GenotypesContext,
    defaultPloidy: i32,
    originalAlleles: &[Allele],
    allelesToKeep: &[Allele],
    gpc: Option<&crate::genotype_prior_calculator::GenotypePriorCalculator>,
    assignmentMethod: GenotypeAssignmentMethod,
) -> HtsResult<GenotypesContext> {
    if assignmentMethod != GenotypeAssignmentMethod::USE_POSTERIOR_PROBABILITIES {
        return subsetAlleles(originalGs, defaultPloidy, originalAlleles, allelesToKeep, assignmentMethod);
    }
    projectAlleles(originalGs, defaultPloidy, originalAlleles, allelesToKeep, |gb, gl, _, _, g| {
        crate::gatk_variant_context_utils_native::posterior::makeGenotypeCall(
            gb, gl, allelesToKeep, g, gpc,
        )
    })
}

fn projectAlleles(
    originalGs: &GenotypesContext,
    defaultPloidy: i32,
    originalAlleles: &[Allele],
    allelesToKeep: &[Allele],
    mut assign: impl FnMut(
        &mut GenotypeBuilder, Option<&[f64]>, usize, f64,
        &ruhtsjdk::htsjdk::variant::variantcontext::Genotype,
    ) -> HtsResult<bool>,
) -> HtsResult<GenotypesContext> {
    let Some(reference) = allelesToKeep.first() else {
        return Err(error(
            "java.lang.IllegalArgumentException: must keep at least one allele",
        ));
    };
    if !reference.isReference() {
        return Err(error(
            "java.lang.IllegalArgumentException: First allele must be the reference allele",
        ));
    }
    let mut result = GenotypesContext::withCapacity(originalGs.size()).map_err(error)?;
    let mut keep = Vec::with_capacity(allelesToKeep.len());
    for a in allelesToKeep {
        let index = originalAlleles.iter().position(|x| x == a).ok_or_else(|| {
            error("java.lang.IllegalArgumentException: the requested alleles are not a subset")
        })? as i32;
        if keep.contains(&index) {
            return Err(error(
                "java.lang.IllegalArgumentException: duplicate subset allele",
            ));
        }
        keep.push(index);
    }
    let nonref = allelesToKeep
        .iter()
        .position(|a| *a == Allele::NON_REF_ALLELE);
    let mut projections: Vec<Projection> = Vec::new();
    let mut scaled = Vec::new();
    for g in originalGs.iterator().map_err(error)? {
        let ploidy = if g.getPloidy() > 0 {
            g.getPloidy()
        } else {
            defaultPloidy
        };
        let p = match projections.iter().position(|p| p.ploidy == ploidy) {
            Some(i) => &projections[i],
            None => {
                projections.push(subsettedPLIndices(
                    ploidy,
                    originalAlleles.len() as i32,
                    &keep,
                )?);
                projections.last().unwrap()
            }
        };
        // The supported modes assign GT on every path. Start with only fields
        // retained by the Java copy, avoiding a copy of PL/AD before projection.
        let mut gb = GenotypeBuilder::new();
        gb.nameOptional(g.getSampleName())
            .DP(g.getDP())
            .phased(g.isPhased())
            .filter(g.getFilters());
        let mut sac = None;
        for (key, value) in g.getExtendedAttributes() {
            match key.as_str() {
                PHRED_SCALED_POSTERIORS_KEY | "GP" | GENOTYPE_PRIOR_KEY => (),
                STRAND_COUNT_BY_SAMPLE_KEY => sac = Some(value),
                _ => {
                    gb.attribute(key, value).map_err(error)?;
                }
            }
        }
        let mut best = 0;
        let mut gq = f64::NEG_INFINITY;
        scaled.clear();
        match g.getPL() {
            Some(pl) if pl.len() == p.expected => {
                // Apply the same division and subtraction as HTSJDK, only to
                // entries retained by this projection. The first maximum wins.
                for &i in &p.indices {
                    let v = f64::from(array(pl, i as usize)?) / -10.0;
                    if !scaled.is_empty() && v > scaled[best] {
                        best = scaled.len();
                    }
                    scaled.push(v);
                }
                let max = scaled[best];
                for v in &mut scaled {
                    *v -= max;
                }
                gq = if scaled.len() > 1 {
                    GenotypeLikelihoods::getGQLog10FromLikelihoods(best as i32, Some(&scaled))
                        .map_err(error)?
                } else {
                    f64::from(g.getGQ()) / -10.0
                };
                // HTSJDK rounds -10 * (GL - max GL) and caps at MAX_PL.
                // For integer input PL the exact result is PL - min(PL).
                // Even across the full i32 domain the floating path differs
                // from that integer by < 0.000002, well below half a unit.
                // Keep the unrounded log values above for GQ and assignment.
                let min = pl[p.indices[best] as usize];
                let normalized = p
                    .indices
                    .iter()
                    .map(|&i| pl[i as usize].saturating_sub(min))
                    .collect::<Vec<_>>();
                gb.PL(normalized);
            }
            None if g.hasGQ() => gq = -0.1 * f64::from(g.getGQ()),
            _ => (),
        }
        if gq != f64::NEG_INFINITY && g.hasGQ() {
            gb.log10PError(gq);
        }
        let gl = (!scaled.is_empty()).then_some(scaled.as_slice());
        let keepAD = assign(&mut gb, gl, best, gq, g)?;
        if let Some(old) = sac {
            let counts = subsetSACAlleles(old, originalAlleles, allelesToKeep)?;
            gb.attribute(
                STRAND_COUNT_BY_SAMPLE_KEY,
                VariantAttribute::Integers(counts),
            )
            .map_err(error)?;
        }
        if keepAD {
            if let Some(old) = g.getAD() {
                let mut ad = keep
                    .iter()
                    .map(|&i| array(old, i as usize))
                    .collect::<HtsResult<Vec<_>>>()?;
                if let Some(j) = nonref {
                    ad[j] = 0;
                }
                gb.AD(ad);
            }
        }
        result.add(gb.make()).map_err(error)?;
    }
    Ok(result)
}
