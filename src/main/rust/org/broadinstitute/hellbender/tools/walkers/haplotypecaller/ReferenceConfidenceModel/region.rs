//! HaplotypeCaller reference confidence for one post-assembly region.
//! Calls keep their identity unless posterior probabilities are requested.
use super::{
    ConfidenceError, OriginalSoftClipBounds, RefVsAnyModel, ReferenceConfidenceModel, ReferenceRead,
    VariantContext,
};
use crate::{
    assembly_based_caller_utils_native::{mapReferencePileups, ReferenceEvidence},
    failure::Failure,
    gatk_variant_context_utils_native::getOverlappingVariantContext,
    read_pileup::ReadPileup,
    simple_interval::SimpleInterval,
    vector_logless_pairhmm_native::Haplotype,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;
use std::borrow::Cow;

#[cfg(feature = "gkl-bgzf")]
use crate::posterior_probabilities_utils_native::{
    calculatePosteriorProbs, calculatePosteriorProbsOwned, PosteriorProbabilitiesOptions,
};

/// A supplied, possibly empty support callset. Build this once for a
/// region and reuse it for both flanks and the variant-containing center.
/// Omitting the source entirely skips the posterior calculation.
#[cfg(feature = "gkl-bgzf")]
pub struct RegionPriors<'p> {
    byStart: std::collections::BTreeMap<i32, Vec<&'p VariantContext>>,
    numRefSamplesForPrior: i32,
}

#[cfg(feature = "gkl-bgzf")]
impl<'p> RegionPriors<'p> {
    const OPTIONS: PosteriorProbabilitiesOptions = PosteriorProbabilitiesOptions {
        snpPriorDirichlet: crate::homo_sapiens_constants::SNP_HETEROZYGOSITY,
        indelPriorDirichlet: crate::homo_sapiens_constants::INDEL_HETEROZYGOSITY,
        useInputSamplesAlleleCounts: false,
        useMLEAC: true,
        ignoreInputSamplesForMissingResources: true,
        useFlatPriorsForIndels: false,
    };

    pub fn new(
        VCpriors: impl IntoIterator<Item = &'p VariantContext>,
        numRefSamplesForPrior: i32,
    ) -> Self {
        let mut priors = Self { byStart: Default::default(), numRefSamplesForPrior };
        // Features have already been selected for the region. As in GATK,
        // only getStart is compared here. Preserve duplicates in input order.
        for vc in VCpriors {
            priors.byStart.entry(vc.getStart()).or_default().push(vc);
        }
        priors
    }

    fn getMatchingPriors(&self, position: i32) -> &[&'p VariantContext] {
        self.byStart.get(&position).map(Vec::as_slice).unwrap_or_default()
    }

    fn apply(
        &self,
        site: Cow<'_, VariantContext>,
        position: i32,
    ) -> Result<VariantContext, ConfidenceError> {
        let resources = self.getMatchingPriors(position);
        let count = self.numRefSamplesForPrior;
        match site {
            Cow::Borrowed(vc) => calculatePosteriorProbs(vc, resources, count, &Self::OPTIONS),
            Cow::Owned(vc) => calculatePosteriorProbsOwned(vc, resources, count, &Self::OPTIONS),
        }
        .map_err(ConfidenceError::Failure)
    }
}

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

impl From<Failure> for ConfidenceError {
    fn from(error: Failure) -> Self {
        Self::Failure(error)
    }
}

fn invalid(reason: &str) -> ConfidenceError {
    ConfidenceError::Failure(Failure(
        3,
        format!("java.lang.IllegalArgumentException: {reason}"),
    ))
}

// Positions in one reference span are visited once in strictly increasing
// order. The rightmost overlap can start here only if a call starts here.
// Among equal starts keep the first matching call, including on mixed contigs.
fn callAtPosition<'v>(
    contig: &str,
    position: i32,
    remaining: &mut &'v [VariantContext],
    ordered: bool,
) -> Option<&'v VariantContext> {
    if !ordered {
        return getOverlappingVariantContext(contig, position, *remaining);
    }
    while let Some((call, rest)) = (*remaining).split_first() {
        let start = call.getStart();
        if start > position {
            break;
        }
        *remaining = rest;
        if start == position && call.getContig() == contig && call.getEnd() >= position {
            return Some(call);
        }
    }
    None
}

impl ReferenceConfidenceModel {
    pub fn calculateRefConfidence<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(
            snps,
            input,
            |_, _| Ok(true),
            #[cfg(feature = "gkl-bgzf")]
            None,
        )
    }

    #[cfg(feature = "gkl-bgzf")]
    pub fn calculateRefConfidenceWithPriors<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v>,
        priors: &RegionPriors<'_>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(snps, input, |_, _| Ok(true), Some(priors))
    }

    pub fn calculateRefConfidenceWithoutSoftClips<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v, OriginalSoftClipBounds>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(
            snps,
            input,
            |read, start| read.coversOriginalPosition(start),
            #[cfg(feature = "gkl-bgzf")]
            None,
        )
    }

    #[cfg(feature = "gkl-bgzf")]
    pub fn calculateRefConfidenceWithoutSoftClipsWithPriors<'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, '_, 'v, OriginalSoftClipBounds>,
        priors: &RegionPriors<'_>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(
            snps, input, |read, start| read.coversOriginalPosition(start), Some(priors),
        )
    }

    pub(crate) fn calculateRefConfidenceFromTags<'r, 'v>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, 'r, 'v, super::OriginalSoftClipTags<'r>>,
        #[cfg(feature = "gkl-bgzf")] priors: Option<&RegionPriors<'_>>,
    ) -> Result<Vec<Cow<'v, VariantContext>>, ConfidenceError> {
        self.calculateRefConfidenceWith(
            snps,
            input,
            |read, start| read.coversOriginalPositionFromTags(start),
            #[cfg(feature = "gkl-bgzf")]
            priors,
        )
    }

    fn calculateRefConfidenceWith<'r, 'v, Bounds>(
        &mut self,
        snps: &mut RefVsAnyModel,
        input: ReferenceConfidenceRegion<'_, 'r, 'v, Bounds>,
        mut keep: impl FnMut(&ReferenceRead<'r, Bounds>, i32) -> Result<bool, ConfidenceError>,
        #[cfg(feature = "gkl-bgzf")] priors: Option<&RegionPriors<'_>>,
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
        let indelSize = input.indelInformativeDepthIndelSize;
        let globalRefOffset = refSpan.getStart() - input.paddedSpan.getStart();
        let contig = refSpan.getContig();
        let mut remaining = input.variantCalls;
        // The start-only cursor is insufficient when an overlapping
        // deletion can select priors from a preceding position.
        #[cfg(feature = "gkl-bgzf")]
        let needOverlap = priors.is_some_and(|p| !p.byStart.is_empty());
        #[cfg(not(feature = "gkl-bgzf"))]
        let needOverlap = false;
        let ordered = !needOverlap
            && remaining.windows(2).all(|v| v[0].getStart() <= v[1].getStart());
        let results = mapReferencePileups(input.header, refSpan, input.evidence, |i, elements| {
            let offset = i as i32;
            let start = refSpan.getStart() + offset;
            // Only a call starting here replaces a reference record. Sites
            // covered by the tail of a deletion still get confidence values.
            let overlap = callAtPosition(contig, start, &mut remaining, ordered);
            let value = if let Some(site) = overlap.filter(|vc| vc.getStart() == start) {
                Cow::Borrowed(site)
            } else {
                let pileup = ReadPileup::new(elements);
                Cow::Owned(self.makeReferenceSite(
                    snps,
                    ploidy,
                    reference,
                    sampleName,
                    globalRefOffset,
                    &pileup,
                    contig,
                    start,
                    offset,
                    indelSize,
                    |read| keep(read, start),
                )?)
            };
            #[cfg(feature = "gkl-bgzf")]
            let value = match priors {
                Some(priors) => {
                    let position = overlap.map_or(start, |vc| vc.getStart());
                    Cow::Owned(priors.apply(value, position)?)
                }
                None => value,
            };
            Ok::<_, ConfidenceError>(value)
        })?;
        // This cleanup follows the successful loop in the Java method,
        // including reads that didn't contribute to any pileup.
        for entry in input.evidence {
            entry.read.clearIndelInformativeBases();
        }
        Ok(results)
    }
}
