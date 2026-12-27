//! Mutect2 output is re-genotyped from per-sample SQ (or TLOD) and AF.
//! These calls may have a different ploidy for every sample at each site.
use super::{
    error, isProperlyPolymorphic, GenotypeBuilder, GenotypeGVCFsEngine,
    GenotypesContext, HtsResult, VariantContext, VariantContextBuilder, VCFHeader,
};
use crate::{
    allele_subsetting_utils::native::{
        filterToMaxNumberOfAltAllelesBasedOnScores, subsetSomaticAlleles,
    },
    gatk_variant_context_utils_native::trimAlleles,
    gatk_vcf_constants::{ALLELE_FRACTION_KEY, SOMATIC_QUALITY_KEY, TUMOR_LOG_10_ODDS_KEY},
    variant_context_getters_native::getAttributeAsDoubleArray,
};

#[derive(Clone, Copy)]
pub(crate) struct SomaticThresholds {
    pub tlodThreshold: f64,
    pub sqThreshold: f64,
    pub afTolerance: f64,
}

fn value(array: Option<&[f64]>, index: usize, name: &str) -> HtsResult<f64> {
    let array = array.ok_or_else(|| error(format!(
        "java.lang.NullPointerException: Cannot load from double array because \"{name}\" is null"
    )))?;
    array.get(index).copied().ok_or_else(|| error(format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
        array.len(),
    )))
}

impl GenotypeGVCFsEngine {
    pub(crate) fn regenotypeSomaticVC(
        &self,
        originalVC: VariantContext,
        includeNonVariants: bool,
        outputHeader: &VCFHeader,
        thresholds: SomaticThresholds,
    ) -> HtsResult<Option<VariantContext>> {
        if originalVC.isVariant()
            && originalVC.getAttributeAsInt("DP", 0).map_err(error)? > 0
        {
            self.callSomaticGenotypes(originalVC, outputHeader, thresholds)
        } else {
            Ok(includeNonVariants.then_some(originalVC))
        }
    }

    fn callSomaticGenotypes(
        &self,
        vc: VariantContext,
        outputHeader: &VCFHeader,
        thresholds: SomaticThresholds,
    ) -> HtsResult<Option<VariantContext>> {
        let SomaticThresholds { tlodThreshold, sqThreshold, afTolerance } = thresholds;
        let mut newGenotypes = GenotypesContext::withCapacity(vc.getNSamples()).map_err(error)?;
        let mut perAlleleLikelihoodSums = vec![0.0; vc.getAlleles().len()];
        for g in vc.getGenotypes().iterator().map_err(error)? {
            let (key, threshold) = if g.hasExtendedAttribute(SOMATIC_QUALITY_KEY) {
                (SOMATIC_QUALITY_KEY, sqThreshold)
            } else {
                (TUMOR_LOG_10_ODDS_KEY, tlodThreshold)
            };
            let likelihoodArray = getAttributeAsDoubleArray(g, key, 0.0)?;
            let variantAFArray = getAttributeAsDoubleArray(g, ALLELE_FRACTION_KEY, 0.0)?;
            let mut variantAFtotal = 0.0;
            let mut calledAlleles = Vec::new();
            for (i, alt) in vc.getAlternateAlleles().iter().enumerate() {
                variantAFtotal += value(variantAFArray.as_deref(), i, "variantAFArray")?;
                let score = value(likelihoodArray.as_deref(), i, "likelihoodArray")?;
                if score > threshold {
                    calledAlleles.push(alt.clone());
                    perAlleleLikelihoodSums[i + 1] += score;
                }
            }
            if variantAFtotal < 1.0 - afTolerance {
                // Short-circuit like the original when AD is absent.
                let includeReference = match g.getAD() {
                    None => true,
                    Some(ad) => *ad.first().ok_or_else(|| error(
                        "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
                    ))? > 0,
                };
                if includeReference { calledAlleles.insert(0, vc.getReference().clone()); }
            }
            let mut gb = GenotypeBuilder::fromGenotype(g);
            gb.alleles(calledAlleles);
            newGenotypes.add(gb.into_genotype()).map_err(error)?;
        }
        let regenotypedVC = vc.withGenotypesOwned(newGenotypes).map_err(error)?;
        // Preserve Math.min's propagation of NaN, unlike f64::min.
        let minThreshold = if tlodThreshold.is_nan() || sqThreshold.is_nan() {
            f64::NAN
        } else {
            tlodThreshold.min(sqThreshold)
        };
        let mut allelesToKeep = vec![regenotypedVC.getReference().clone()];
        for (i, alt) in regenotypedVC.getAlternateAlleles().iter().enumerate() {
            if perAlleleLikelihoodSums[i + 1] > minThreshold {
                allelesToKeep.push(alt.clone());
            }
        }
        let maxAltAlleles = self.args.maxAlternateAlleles;
        if regenotypedVC.getNAlleles() - 1 > maxAltAlleles {
            if maxAltAlleles < 0 {
                return Err(error(format!("java.lang.IllegalArgumentException: {maxAltAlleles}")));
            }
            // GATK 4.7.0.0 ranks the reduced list against the original
            // score array, without compacting scores for rejected alleles.
            allelesToKeep = filterToMaxNumberOfAltAllelesBasedOnScores(
                maxAltAlleles, &allelesToKeep, &perAlleleLikelihoodSums,
            )?;
        }
        if allelesToKeep.len() == 1 { return Ok(None); }
        if allelesToKeep.len() == regenotypedVC.getAlleles().len() {
            return Ok(Some(regenotypedVC));
        }
        let indices = regenotypedVC.getAlleleIndices(&allelesToKeep);
        let reducedGenotypes = subsetSomaticAlleles(
            outputHeader, regenotypedVC.getGenotypes(), &allelesToKeep, &indices,
        )?;
        let mut builder = VariantContextBuilder::fromVariant(&regenotypedVC);
        builder.alleles(allelesToKeep).genotypes(reducedGenotypes);
        let trimmedVC = trimAlleles(builder.makeOwned().map_err(error)?, true, true)?;
        Ok(isProperlyPolymorphic(&trimmedVC)?.then_some(trimmedVC))
    }
}
