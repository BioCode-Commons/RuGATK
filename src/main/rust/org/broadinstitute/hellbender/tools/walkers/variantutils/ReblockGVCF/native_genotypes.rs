//! Genotype selection and hom-ref conversion for ReblockGVCF.
#![allow(non_snake_case)]
use super::Options;
use crate::{
    allele_subsetting_utils::native::{calculateMostLikelyAlleles, subsetAlleles},
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::makeGenotypeCall,
    gatk_vcf_constants::{MIN_DP_FORMAT_KEY, TREE_SCORE},
    genotype_allele_counts::GenotypeAlleleCounts,
    genotype_assignment_method::GenotypeAssignmentMethod,
    reblocking_gvcf_block_combiner_native::ReblockingGVCFBlockCombiner,
    reference_context_native::ReferenceContext,
    variant_context_getters_native::attributeValueToDoubleArray,
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    Allele, Genotype, GenotypeBuilder, GenotypeLikelihoods, VariantAttribute, VariantAttributes,
    VariantContext, VariantContextBuilder,
};
use rupicard_jdk::java::lang::math::round_f64;
use std::{borrow::Cow, sync::Arc};

pub(super) fn error(e: impl std::fmt::Display) -> Failure {
    Failure(3, e.to_string())
}

pub(super) fn genotype(vc: &VariantContext) -> HtsResult<&Arc<Genotype>> {
    vc.getGenotypes().get(0).map_err(error)
}

pub(super) fn element(values: &[i32], i: usize) -> HtsResult<i32> {
    values.get(i).copied().ok_or_else(|| Failure(3, format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", values.len()
    )))
}

pub(super) fn secondSmallestMinusSmallest(values: &[i32]) -> i32 {
    if values.len() < 2 { return 0; }
    let mut smallest = values[0];
    let mut second = i32::MAX;
    for &v in &values[1..] {
        if v < smallest {
            second = smallest;
            smallest = v;
        } else if v < second {
            second = v;
        }
    }
    second.wrapping_sub(smallest)
}

pub(super) fn hasGenotypeValuesArray(key: Option<&str>, g: &Genotype) -> bool {
    g.hasPL() || key.is_some_and(|k| g.hasExtendedAttribute(k))
}

pub(super) fn getGenotypePosteriorsOtherwiseLikelihoods<'g>(
    g: &'g Genotype, key: Option<&str>,
) -> HtsResult<Option<Cow<'g, [i32]>>> {
    let Some(key) = key else { return Ok(g.getPL().map(Cow::Borrowed)); };
    g.withExtendedAttribute(key, |value| {
        let values = match value {
            None => return Ok(g.getPL().map(Cow::Borrowed)),
            // Integer -> double -> Math.round -> int preserves every i32.
            // Borrow a typed array for the duration of this single lookup.
            Some(VariantAttribute::Integers(v)) => v.clone(),
            Some(VariantAttribute::Doubles(v)) =>
                v.iter().map(|&x| round_f64(x) as i32).collect(),
            other => attributeValueToDoubleArray(other, key, 0.0)?
                .ok_or_else(|| error("java.lang.NullPointerException"))?
                .into_iter().map(|x| round_f64(x) as i32).collect(),
        };
        Ok(Some(Cow::Owned(values)))
    })
}

fn minElementIndex(values: &[i32]) -> HtsResult<usize> {
    values.iter().enumerate().min_by_key(|(_, v)| **v).map(|(i, _)| i)
        .ok_or_else(|| error("java.lang.IllegalArgumentException: array must not be empty"))
}

fn isConcreteAlt(a: &Allele) -> bool {
    !a.isReference() && !a.isSymbolic() && *a != Allele::SPAN_DEL
}

fn isNoCalledHomRef(key: Option<&str>, g: &Genotype) -> HtsResult<bool> {
    if !g.isNoCall() || !hasGenotypeValuesArray(key, g) { return Ok(false); }
    let values = getGenotypePosteriorsOtherwiseLikelihoods(g, key)?
        .ok_or_else(|| error("java.lang.NullPointerException"))?;
    Ok(element(&values, 0)? == 0)
}

pub(super) fn isMonomorphicCallWithAlts(vc: &VariantContext, options: &Options) -> HtsResult<bool> {
    let g = genotype(vc)?;
    let key = options.posteriorsKey.as_deref();
    Ok(hasGenotypeValuesArray(key, g)
        && (g.isHomRef() || isNoCalledHomRef(key, g)?
            || g.getPL().map(minElementIndex).transpose()? == Some(0))
        && vc.getAlternateAlleles().iter().any(isConcreteAlt))
}

// Both callers of asAlleleList use only membership. Check the full range
// before dereferencing any index, then visit each distinct allele once.
fn finalAlleles(vc: &VariantContext, g: &Genotype, pls: &[i32]) -> HtsResult<GenotypeAlleleCounts> {
    let best = minElementIndex(pls)? as i32;
    let counts = crate::genotypes_cache::get(g.getPloidy(), best).map_err(error)?;
    let n = vc.getAlleles().len();
    if let Some(index) = counts.maximum_allele_index() {
        if index as usize > n {
            return Err(error("java.lang.IllegalArgumentException: the provided alleles to use does not contain an element for the maximum allele"));
        }
        if index as usize == n {
            return Err(error(format!("java.lang.IndexOutOfBoundsException: Index {index} out of bounds for length {n}")));
        }
    }
    Ok(counts)
}

pub(super) fn shouldBeReblocked(vc: &VariantContext, options: &Options) -> HtsResult<bool> {
    if !vc.hasGenotypes() {
        return Err(error("java.lang.IllegalStateException: Variant contexts must contain genotypes to be reblocked."));
    }
    let g = genotype(vc)?;
    let Some(pls) = getGenotypePosteriorsOtherwiseLikelihoods(g, options.posteriorsKey.as_deref())?
    else { return Ok(true); };
    let counts = finalAlleles(vc, g, &pls)?;
    let calls = counts.allele_counts().iter().map(|&(i, _)| &vc.getAlleles()[i as usize]);
    Ok(f64::from(pls[0]) < options.rgqThreshold
        || !calls.clone().any(isConcreteAlt)
        || calls.into_iter().any(|a| *a == Allele::NON_REF_ALLELE)
        || (!g.hasPL() && !g.hasGQ())
        || vc.getAttributeAsDouble(TREE_SCORE, 0.0).map_err(error)? < options.treeScoreThreshold)
}

pub(super) fn getCalledGenotype(vc: &VariantContext, options: &Options) -> HtsResult<Arc<Genotype>> {
    let g = genotype(vc)?;
    let pls = getGenotypePosteriorsOtherwiseLikelihoods(g, options.posteriorsKey.as_deref())?
        .ok_or_else(|| error(format!(
            "java.lang.IllegalStateException: Cannot verify called genotype without likelihoods or posteriors.  Error at {}:{}",
            vc.getContig(), vc.getStart()
        )))?;
    let counts = finalAlleles(vc, g, &pls)?;
    // Java List.containsAll does not require equal allele multiplicities.
    if !g.isNoCall() && g.getAlleles().iter().all(|called| {
        counts.allele_counts().iter().any(|&(i, _)| &vc.getAlleles()[i as usize] == called)
    }) {
        return Ok(Arc::clone(g));
    }
    // PP can trigger the recall, but the input to the caller is always PL.
    let likelihoods = g.getLikelihoods().ok_or_else(|| error(
        "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.variantcontext.GenotypeLikelihoods.getAsVector()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getLikelihoods()\" is null"
    ))?;
    let gl = likelihoods.getAsVector().map_err(error)?
        .ok_or_else(|| error("java.lang.NullPointerException"))?;
    let mut best = 0;
    for i in 1..gl.len() {
        if gl[i] > gl[best] { best = i; }
    }
    let gq = GenotypeLikelihoods::getGQLog10FromLikelihoods(best as i32, Some(gl)).map_err(error)?;
    let mut gb = GenotypeBuilder::fromGenotype(g);
    makeGenotypeCall(
        &mut gb, GenotypeAssignmentMethod::USE_PLS_TO_ASSIGN, Some(gl), best, gq, vc.getAlleles(), g,
    )?;
    Ok(Arc::new(gb.make()))
}

fn zeroPL(g: &Genotype) -> HtsResult<Vec<i32>> {
    let n = GenotypeLikelihoods::numLikelihoods(2, g.getPloidy()).map_err(error)?;
    Ok(vec![0; n as usize])
}

fn bestAlt(vc: &VariantContext, g: &Genotype, keep: bool) -> HtsResult<Allele> {
    let alleles = calculateMostLikelyAlleles(vc, g.getPloidy(), 1, keep)?;
    Ok(alleles.iter().find(|a| !a.isReference()).cloned().unwrap_or(Allele::NON_REF_ALLELE))
}

fn subsetHomRefPosteriorsToRefVersusNonRef(
    vc: &VariantContext, g: &Genotype, key: &str, gb: &mut GenotypeBuilder,
) -> HtsResult<()> {
    let alt = bestAlt(vc, g, false)?;
    // getGLIndicesOfAlternateAllele always returns the three diploid
    // indices. Keep the original indexing errors for other ploidies.
    let indices = vc.getGLIndicesOfAlternateAllele(&alt).map_err(error)?;
    if let Some(old) = getGenotypePosteriorsOtherwiseLikelihoods(g, Some(key))? {
        let mut newPLs = zeroPL(g)?;
        for (i, index) in indices.into_iter().enumerate() {
            let value = element(&old, index as usize)?;
            element(&newPLs, i)?;
            newPLs[i] = value;
        }
        let base = element(&newPLs, 0)?;
        if base != 0 {
            for v in &mut newPLs { *v = v.wrapping_sub(base).max(0); }
        }
        gb.GQ(secondSmallestMinusSmallest(&newPLs)).PL(newPLs);
    }
    Ok(())
}

pub(super) fn changeCallToHomRefVersusNonRef(
    vc: &VariantContext, attrMap: &mut VariantAttributes, options: &Options,
) -> HtsResult<GenotypeBuilder> {
    let g = genotype(vc)?;
    let reference = vc.getReference();
    let key = options.posteriorsKey.as_deref();
    let mut gb = if key.is_none() && (!g.hasPL() || element(g.getPL().unwrap_or_default(), 0)? != 0) {
        let mut b = GenotypeBuilder::fromGenotypeWithAttributes(g, VariantAttributes::new());
        b.PL(zeroPL(g)?).GQ(0).noAD();
        b
    } else if let Some(k) = key.filter(|k| g.hasExtendedAttribute(k)) {
        let mut b = GenotypeBuilder::fromGenotype(g);
        subsetHomRefPosteriorsToRefVersusNonRef(vc, g, k, &mut b)?;
        b
    } else {
        let keep = [reference.clone(), bestAlt(vc, g, true)?];
        let subset = subsetAlleles(vc.getGenotypes(), g.getPloidy(), vc.getAlleles(), &keep,
            GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL)?;
        let gt = subset.get(0).map_err(error)?;
        let mut b = GenotypeBuilder::fromGenotypeWithAttributes(gt, VariantAttributes::new());
        if !gt.hasGQ() { b.GQ(0); }
        if !gt.hasPL() { b.PL(zeroPL(g)?); }
        b
    };
    let depth = if vc.hasAttribute("DP") {
        Some(vc.getAttributeAsInt("DP", 0).map_err(error)?)
    } else {
        g.getAD().map(|ad| crate::math_utils::sum_ints(ad) as i32)
    };
    if let Some(dp) = depth {
        gb.DP(dp).attribute(MIN_DP_FORMAT_KEY, VariantAttribute::Integer(dp)).map_err(error)?;
    }
    let outputRef = if reference.length() > 1 || g.getAlleles().contains(&Allele::SPAN_DEL)
        || g.getAlleles().contains(&Allele::NO_CALL)
    {
        let base = reference.getBases().first().copied().ok_or_else(|| error(
            "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
        ))?;
        Allele::createByte(base, true).map_err(error)?
    } else {
        reference.clone()
    };
    attrMap.insert("END".into(), VariantAttribute::Integer(vc.getEnd()));
    gb.alleles(vec![outputRef; g.getPloidy() as usize]);
    Ok(gb)
}

pub(super) fn lowQualVariantToGQ0HomRef(
    vc: &VariantContext, options: &Options, overlappingEnd: Option<i32>,
    reference: &mut ReferenceContext,
) -> HtsResult<Option<VariantContextBuilder>> {
    if options.dropLowQuals && (!isMonomorphicCallWithAlts(vc, options)? || !genotype(vc)?.isCalled()) {
        return Ok(None);
    }
    let mut attrs = VariantAttributes::new();
    let g = changeCallToHomRefVersusNonRef(vc, &mut attrs, options)?.make();
    let first = g.getAlleles().first().cloned().ok_or_else(|| error(
        "java.lang.IndexOutOfBoundsException: Index 0 out of bounds for length 0"
    ))?;
    let mut builder = VariantContextBuilder::fromVariant(vc);
    builder.alleles([first, Allele::NON_REF_ALLELE]).genotypeList([g]);
    if let Some(end) = overlappingEnd.filter(|&e| vc.getStart() <= e) {
        let start = end.wrapping_add(1);
        if start > vc.getEnd() { return Ok(None); }
        ReblockingGVCFBlockCombiner::moveBuilderStart(&mut builder, start, reference)?;
    }
    builder.unfiltered().log10PError(VariantContext::NO_LOG10_PERROR).attributes(&attrs);
    Ok(Some(builder))
}
