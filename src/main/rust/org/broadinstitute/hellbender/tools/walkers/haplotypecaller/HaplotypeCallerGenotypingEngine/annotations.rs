use super::{makeAnnotatedCall, variantError, DragstrParams, DragstrReferenceAnalyzer};
use crate::{
    called_haplotypes_native::{CalledHaplotypeSet, MappedHaplotype},
    dragstr_variant_context_annotations::annotateForVCF,
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::containsInlineIndel,
    gatk_vcf_constants::POSSIBLE_FP_ADJACENT_TP_KEY,
    math_utils_native::Log10Math,
    simple_interval::SimpleInterval,
    utils::GaussianSource,
    variant_annotator_engine_native::{
        reads::{AnnotationRead, GenotypeAnnotation, ReadEvidence, VariantAnnotatorEngine},
        InfoFieldAnnotation,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::variantcontext::{Allele, VariantAttribute, VariantContext, VariantContextBuilder},
};

/// Shared for a traversal. Keep the single-shot warnings and QD generator
/// alive across regions, including regions with no retained calls.
pub struct CallAnnotations<'a> {
    pub annotationEngine: &'a mut VariantAnnotatorEngine,
    pub genotypeAnnotations: &'a [GenotypeAnnotation],
    pub infoAnnotations: &'a [InfoFieldAnnotation],
    pub useRawAnnotations: bool,
    pub sequenceDictionary: &'a SAMSequenceDictionary,
    pub math: &'a Log10Math,
    pub random: &'a mut dyn GaussianSource,
}

/// The mapper refers to the untrimmed call. Retain just the matching
/// groups until any per-event BAM tags have been committed to the reads.
pub(crate) struct AnnotatedEvent<'m, 'a> {
    pub call: VariantContext,
    pub support: Vec<&'m [&'m MappedHaplotype<'a>]>,
}

impl CallAnnotations<'_> {
    /// Evidence has passed prepareReadAlleleLikelihoodsForAnnotation.
    /// Preserve the genotyper's original alleles when looking up support,
    /// even when a reverse trim changes the output representation.
    #[allow(clippy::too_many_arguments)]
    pub fn annotateCalledEvent<'a, R: AnnotationRead>(
        &mut self,
        call: VariantContext,
        evidence: &ReadEvidence<'_, R>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        loc: i32,
        mergedVC: &VariantContext,
        mergedAllelesListSizeBeforePossibleTrimming: usize,
        suspicious: bool,
        dragstrs: Option<(&DragstrParams, &DragstrReferenceAnalyzer<'_>)>,
        alleleMapper: &[(Allele, Vec<&MappedHaplotype<'a>>)],
        calledHaplotypes: &mut CalledHaplotypeSet<'a>,
        warn: &mut impl FnMut(&str),
    ) -> HtsResult<VariantContext> {
        let event = self.annotateCalledEventWithOverlaps(
            call, evidence, reference, refLoc, loc, mergedVC,
            mergedAllelesListSizeBeforePossibleTrimming, suspicious, dragstrs,
            alleleMapper, warn, Ok,
        )?;
        for group in event.support {
            calledHaplotypes.addGroup(group)?;
        }
        Ok(event.call)
    }

    /// Apply resource matching after read annotations but before reverse
    /// trimming changes allele spellings or the interval used to match them.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn annotateCalledEventWithOverlaps<'m, 'a, R: AnnotationRead>(
        &mut self,
        call: VariantContext,
        evidence: &ReadEvidence<'_, R>,
        reference: &[u8],
        refLoc: &SimpleInterval,
        loc: i32,
        mergedVC: &VariantContext,
        mergedAllelesListSizeBeforePossibleTrimming: usize,
        suspicious: bool,
        dragstrs: Option<(&DragstrParams, &DragstrReferenceAnalyzer<'_>)>,
        alleleMapper: &'m [(Allele, Vec<&'m MappedHaplotype<'a>>)],
        warn: &mut impl FnMut(&str),
        annotateOverlaps: impl FnOnce(VariantContext) -> HtsResult<VariantContext>,
    ) -> HtsResult<AnnotatedEvent<'m, 'a>> {
        let support = call
            .getAlleles()
            .iter()
            .filter_map(|a| {
                alleleMapper
                    .iter()
                    .find(|(allele, _)| allele == a)
                    .map(|(_, group)| group.as_slice())
            })
            .collect::<Vec<_>>();
        let mut annotatedCall = makeAnnotatedCall(
            reference,
            refLoc,
            self.sequenceDictionary,
            mergedVC,
            mergedAllelesListSizeBeforePossibleTrimming,
            call,
            |vc, _| {
                let annotated = self.annotationEngine.annotateContext(
                    vc,
                    evidence,
                    self.genotypeAnnotations,
                    self.infoAnnotations,
                    self.useRawAnnotations,
                    self.math,
                    self.random,
                    warn,
                )?;
                annotateOverlaps(annotated)
            },
        )?;
        if suspicious {
            if annotatedCall.hasAttribute(POSSIBLE_FP_ADJACENT_TP_KEY) {
                return Err(Failure(3,format!(
                    "java.lang.IllegalStateException: Attempting to overwrite key->value binding: key = {POSSIBLE_FP_ADJACENT_TP_KEY} this = {}",
                    annotatedCall.getCommonInfo()
                )));
            }
            let mut builder = VariantContextBuilder::fromOwnedVariant(annotatedCall);
            builder.attribute(POSSIBLE_FP_ADJACENT_TP_KEY, VariantAttribute::Boolean(true));
            annotatedCall = builder.makeOwned().map_err(variantError)?;
        }
        if let Some((params, strs)) = dragstrs {
            if containsInlineIndel(&annotatedCall) {
                let strOffset = loc.wrapping_sub(refLoc.getStart()).wrapping_add(1);
                annotatedCall = annotateForVCF(
                    &annotatedCall,
                    params,
                    strs.period(strOffset)?,
                    strs.repeatLength(strOffset)?,
                )?;
            }
        }
        Ok(AnnotatedEvent { call: annotatedCall, support })
    }
}
