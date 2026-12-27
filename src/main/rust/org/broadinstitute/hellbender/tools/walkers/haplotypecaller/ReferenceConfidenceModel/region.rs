//! HaplotypeCaller reference confidence for one post-assembly region.
//! This overload has no priors. Existing calls retain their original identity.
use super::{
    ConfidenceError, OriginalSoftClipBounds, RefVsAnyModel, RefVsAnyResult,
    ReferenceConfidenceModel, ReferenceRead, VariantContext,
};
use crate::{
    assembly_based_caller_utils_native::{getPileupsOverReference, ReferenceEvidence},
    failure::Failure,
    gatk_variant_context_utils_native::getOverlappingVariantContext,
    read_pileup::ReadPileup,
    simple_interval::SimpleInterval,
    vector_logless_pairhmm_native::Haplotype,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::borrow::Cow;

/// Projection of the region, called haplotypes and likelihoods used by
/// calculateRefConfidence. As in GATK, offsets are relative to the assembly
/// region's padded span, not the (possibly larger) paddedReferenceLoc.
pub struct ReferenceConfidenceRegion<'a, 'r, 'v, Bounds = ()> {
    pub refHaplotype: Haplotype<'a>,
    pub calledHaplotypes: &'a [Haplotype<'a>],
    pub header: &'a SAMFileHeader,
    pub span: &'a SimpleInterval,
    pub paddedSpan: &'a SimpleInterval,
    pub samples: &'a [&'a str],
    pub ploidy: i32,
    pub evidence: &'a mut [ReferenceEvidence<'r, Bounds>],
    pub variantCalls: &'v [VariantContext],
    pub indelInformativeDepthIndelSize: i32,
}

fn invalid(reason: &str) -> ConfidenceError {
    ConfidenceError::Failure(Failure(
        3,
        format!("java.lang.IllegalArgumentException: {reason}"),
    ))
}

impl ReferenceConfidenceModel {
    pub fn calculateRefConfidence<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(snps, input, |model, ploidy, pileup, base, _| {
            model
                .calcGenotypeLikelihoodsAfterAssembly(ploidy, pileup, base)
                .map_err(ConfidenceError::Alignment)
        })
    }

    pub fn calculateRefConfidenceWithoutSoftClips<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v, OriginalSoftClipBounds>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(snps, input, |model, ploidy, pileup, base, start| {
            model.calcGenotypeLikelihoodsWithoutSoftClips(ploidy, pileup, base, start)
        })
    }

    fn calculateRefConfidenceWith<'r, 'v, Bounds>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, 'r, 'v, Bounds>,
        mut calculate: impl FnMut(
            &mut RefVsAnyModel,
            i32,
            &ReadPileup<'_, ReferenceRead<'r, Bounds>>,
            u8,
            i32,
        ) -> Result<RefVsAnyResult, ConfidenceError>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        if !input.calledHaplotypes.contains(&input.refHaplotype) {
            return Err(invalid("calledHaplotypes must contain the refHaplotype"));
        }
        let [sampleName] = input.samples else {
            return Err(invalid(&format!(
                "readLikelihoods must contain exactly one sample but it contained {}",
                input.samples.len()
            )));
        };
        let reference = input.refHaplotype.bases;
        let refSpan = input.span;
        if reference.len() != input.paddedSpan.size() as usize {
            return Err(invalid(&format!(
                "refHaplotype {} and activeRegion location size {} are different",
                reference.len(),
                refSpan.size()
            )));
        }
        let ploidy = input.ploidy;
        let refPileups = getPileupsOverReference(input.header, refSpan, input.evidence)
            .map_err(ConfidenceError::Failure)?;
        let mut results = Vec::with_capacity(refPileups.len());
        let globalRefOffset = refSpan.getStart() - input.paddedSpan.getStart();
        let contig = refSpan.getContig();
        for (i, elements) in refPileups.iter().enumerate() {
            let offset = i as i32;
            let start = refSpan.getStart() + offset;
            // Only a call starting here replaces a reference record. Sites
            // covered by the tail of a deletion still get confidence values.
            if let Some(site) = getOverlappingVariantContext(contig, start, input.variantCalls)
                .filter(|site| site.getStart() == start)
            {
                results.push(Cow::Borrowed(site));
            } else {
                let pileup = ReadPileup::new(elements);
                results.push(Cow::Owned(self.makeReferenceSite(
                    ploidy,
                    reference,
                    sampleName,
                    globalRefOffset,
                    &pileup,
                    contig,
                    start,
                    offset,
                    input.indelInformativeDepthIndelSize,
                    |base| calculate(snps, ploidy, &pileup, base, start),
                )?));
            }
        }
        // This cleanup follows the successful loop in the Java method,
        // including reads that didn't contribute to any pileup.
        for entry in input.evidence {
            entry.read.clearIndelInformativeBases();
        }
        Ok(results)
    }
}
