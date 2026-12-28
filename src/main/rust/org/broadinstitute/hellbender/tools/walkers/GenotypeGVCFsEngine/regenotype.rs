//! GenotypeGVCFsEngine methods for native HTSJDK records.
#![allow(non_snake_case)]

#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
#[path = "somatic.rs"]
mod somatic;
#[cfg(all(feature = "jvm-free", not(feature = "htsjdk-jni")))]
pub(crate) use somatic::SomaticThresholds;

use crate::{
    allele_frequency_calculator_native::AlleleFrequencyCalculator,
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::{isProperlyPolymorphic, reverseTrimAlleles},
    gatk_vcf_constants::{
        AS_QUAL_KEY, MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY,
        NUMBER_OF_DISCOVERED_ALLELES_KEY,
    },
    genotype_gvcfs_engine_native::{cleanupGenotypeAnnotationsAs, excludeFromAnnotations},
    genotyping_engine_native::{GenotypingArguments, GenotypingEngine},
    output_mode::OutputMode,
    reference_confidence_variant_context_merger::native_annotations::generateAnnotationValueVector,
    variant_context_getters_native::attributeToList,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        Allele, Genotype, GenotypeBuilder, GenotypesContext, VariantAttribute as Value,
        VariantAttributes, VariantContext, VariantContextBuilder,
    },
    vcf::{VCFHeader, VCFHeaderLineCount},
};
use std::sync::Arc;

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

pub fn addGenotypingAnnotations(
    originalAttributes: &VariantAttributes,
    newVC: &VariantContext,
) -> HtsResult<VariantContext> {
    let mut builder = VariantContextBuilder::fromVariant(newVC);
    builder.attributes(originalAttributes);
    // MLE keys are written even if the call has no alternate alleles.
    for key in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
        builder.attribute(key, newVC.getAttribute(key).cloned().unwrap_or(Value::Null));
    }
    for key in [NUMBER_OF_DISCOVERED_ALLELES_KEY, AS_QUAL_KEY] {
        if let Some(value) = newVC.getAttribute(key) {
            builder.attribute(key, value.clone());
        }
    }
    builder.makeOwned().map_err(error)
}

pub fn assignNoCallsAnnotationExcludedGenotypes(
    genotypes: &GenotypesContext,
) -> HtsResult<GenotypesContext> {
    let input = genotypes.iterator().map_err(error)?;
    let mut result = Vec::with_capacity(input.len());
    let mut diploid: Option<Arc<[Allele]>> = None;
    for old in input {
        if excludeFromAnnotations(old) {
            let mut called = GenotypeBuilder::fromGenotype(old);
            let ploidy = old.getAlleles().len();
            if ploidy == 2 {
                let pair = diploid.get_or_insert_with(|| Arc::from([Allele::NO_CALL, Allele::NO_CALL]));
                called.shared_alleles(Arc::clone(pair));
            } else {
                called.alleles(vec![Allele::NO_CALL; ploidy]);
            }
            result.push(Arc::new(called.into_genotype()));
        } else {
            result.push(Arc::clone(old));
        }
    }
    Ok(GenotypesContext::fromGenotypes(result))
}

pub fn subsetAlleleSpecificFormatFields(
    outputHeader: &VCFHeader,
    originalGs: &GenotypesContext,
    relevantIndices: &[i32],
) -> HtsResult<GenotypesContext> {
    let input = originalGs.iterator().map_err(error)?;
    let mut out = Vec::with_capacity(input.len());
    for g in input {
        // Examine every header in the original order. An unchanged sample
        // can retain its genotype without copying the extended attributes.
        let changed = g.withExtendedAttributes(|attrs| -> HtsResult<Option<VariantAttributes>> {
            let mut copy = None;
            for (key, old) in attrs {
                let line = outputHeader.getFormatHeaderLine(key).ok_or_else(|| error(
                    "java.lang.NullPointerException: Cannot invoke \"htsjdk.variant.vcf.VCFFormatHeaderLine.getCountType()\" because \"headerLine\" is null"
                ))?;
                let count = line.getCountType();
                let scalar = count == VCFHeaderLineCount::INTEGER && line.getCount().map_err(error)? == 1;
                let primary = Genotype::isForbiddenKey(key);
                if !primary && (scalar || (!matches!(count, VCFHeaderLineCount::A | VCFHeaderLineCount::R)
                    && matches!(old, Value::List(_))))
                {
                    continue;
                }
                let fields = copy.get_or_insert_with(|| attrs.clone());
                let slot = fields.get_mut(key).expect("existing FORMAT key in copied attributes");
                let raw = if primary {
                    // For the six primary keys getAnyAttribute reads the
                    // genotype columns directly, without entering the map.
                    g.getAnyAttribute(key).unwrap_or(Value::Null)
                } else {
                    std::mem::replace(slot, Value::Null)
                };
                *slot = if scalar {
                    raw
                } else {
                    Value::List(generateAnnotationValueVector(
                        count, attributeToList(raw), relevantIndices,
                    )?)
                };
            }
            // A newly built genotype also normalizes empty and PASS filters.
            if copy.is_none() && matches!(g.getFilters(), Some("" | "PASS")) {
                copy = Some(attrs.clone());
            }
            Ok(copy)
        })?;
        out.push(match changed {
            Some(attrs) => Arc::new(GenotypeBuilder::fromGenotypeWithAttributes(g, attrs).into_genotype()),
            None => Arc::clone(g),
        });
    }
    Ok(GenotypesContext::fromGenotypes(out))
}

/// Annotation implementations receive the untrimmed call and source VC
/// together. The active feature and reference contexts belong to the caller.
pub trait VariantAnnotatorEngine {
    fn finalizeAnnotations(
        &mut self,
        call: VariantContext,
        original: &VariantContext,
    ) -> HtsResult<VariantContext>;

    /// For hom-ref calls the original predicate selects only RankSumTest,
    /// RMSMappingQuality and AS_RMSMappingQuality.
    fn annotateContext(&mut self, vc: VariantContext, homRef: bool) -> HtsResult<VariantContext>;
}

pub struct GenotypeGVCFsEngine {
    genotypingEngine: GenotypingEngine,
    forceOutputGenotypingEngine: GenotypingEngine,
    calculator: AlleleFrequencyCalculator,
    args: GenotypingArguments,
    keepSB: bool,
}

impl GenotypeGVCFsEngine {
    pub fn new(
        calculator: AlleleFrequencyCalculator,
        args: GenotypingArguments,
        standardConfidenceForCalling: f64,
        keepSB: bool,
    ) -> Self {
        // Separate deletion histories are required when a force-output
        // interval starts or ends within a deletion.
        let engine = |mode| GenotypingEngine::new(mode, standardConfidenceForCalling, false);
        Self {
            genotypingEngine: engine(OutputMode::EMIT_VARIANTS_ONLY),
            forceOutputGenotypingEngine: engine(OutputMode::EMIT_ALL_ACTIVE_SITES),
            calculator,
            args,
            keepSB,
        }
    }

    pub fn calculateGenotypes(
        &mut self,
        vc: &VariantContext,
        forceOutput: bool,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        let engine = if forceOutput {
            &mut self.forceOutputGenotypingEngine
        } else {
            &mut self.genotypingEngine
        };
        engine.calculateGenotypes(vc, &self.calculator, &self.args, warn)
    }

    fn cleanup(vc: VariantContext, createRefGTs: bool, keepSB: bool) -> HtsResult<VariantContext> {
        let gt = cleanupGenotypeAnnotationsAs(&vc, createRefGTs, keepSB)?;
        let gc = GenotypesContext::fromGenotypes(gt);
        vc.withGenotypesOwned(gc).map_err(error)
    }

    pub fn regenotypeVC(
        &mut self,
        originalVC: VariantContext,
        includeNonVariants: bool,
        outputHeader: &VCFHeader,
        annotationEngine: &mut impl VariantAnnotatorEngine,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<Option<VariantContext>> {
        let result = if originalVC.isVariant()
            && originalVC.getAttributeAsInt("DP", 0).map_err(error)? > 0
        {
            let Some(call) = self.calculateGenotypes(&originalVC, includeNonVariants, warn)? else {
                return Ok(None);
            };
            if !isProperlyPolymorphic(&call)? && !includeNonVariants {
                return Ok(None);
            }
            let annotated = addGenotypingAnnotations(originalVC.getAttributes(), &call)?;
            let finalized = annotationEngine.finalizeAnnotations(annotated, &originalVC)?;
            let indices = originalVC.getAlleleIndices(call.getAlleles());
            // Reducible annotations refer to original, untrimmed alleles.
            let trimmed = reverseTrimAlleles(finalized)?;
            let updated =
                subsetAlleleSpecificFormatFields(outputHeader, trimmed.getGenotypes(), &indices)?;
            trimmed.withGenotypesOwned(updated).map_err(error)?
        } else {
            originalVC
        };
        if result.isPolymorphicInSamples().map_err(error)?
            && result.getAttributeAsInt("DP", 0).map_err(error)? > 0
        {
            let genotypes = assignNoCallsAnnotationExcludedGenotypes(result.getGenotypes())?;
            let updated = result.withGenotypesOwned(genotypes).map_err(error)?;
            let annotated = annotationEngine.annotateContext(updated, false)?;
            Self::cleanup(annotated, false, self.keepSB).map(Some)
        } else if includeNonVariants {
            let pre = Self::cleanup(result, true, false)?;
            annotationEngine.annotateContext(pre, true).map(Some)
        } else {
            Ok(None)
        }
    }
}
