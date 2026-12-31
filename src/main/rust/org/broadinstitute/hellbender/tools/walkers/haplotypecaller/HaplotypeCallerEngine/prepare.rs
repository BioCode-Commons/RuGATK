//! HaplotypeCallerEngine.callRegion up to the first assembly or
//! reference-model call. The standard caller selects the local ploidy
//! engine before this stage. Feature queries cover the padded span.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::splitVariantContextToEvents,
    genotype_assignment_method::GenotypeAssignmentMethod::BEST_MATCH_TO_ORIGINAL,
    haplotype_event_native::Event,
    queryname_sam::exception,
    read_walker_native::library::read_group,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord},
    variant::variantcontext::VariantContext,
};
use std::borrow::Borrow;

pub struct SampleSelection<'a> {
    pub samplesList: Vec<&'a str>,
    /// The Java engine clears this option for a single-sample header.
    pub sampleNameToUse: Option<&'a str>,
}

pub fn initializeSamples<'a>(
    readsHeader: &'a SAMFileHeader,
    sampleNameToUse: Option<&str>,
) -> HtsResult<SampleSelection<'a>> {
    let mut samplesList: Vec<_> = readsHeader
        .getReadGroups()
        .iter()
        .filter_map(|g| g.getSample())
        .collect();
    samplesList.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    samplesList.dedup();
    let target = match sampleNameToUse {
        Some(name) => {
            let sample = samplesList.iter().copied().find(|item|*item==name)
                .ok_or_else(||Failure(1,"org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue: Argument --sample_name has a bad value: Specified name does not exist in input bam files".into()))?;
            if samplesList.len() == 1 {
                None
            } else {
                samplesList.clear();
                samplesList.push(sample);
                Some(sample)
            }
        }
        None => None,
    };
    Ok(SampleSelection {
        samplesList,
        sampleNameToUse: target,
    })
}

pub fn removeReadsFromAllSamplesExcept<R: Borrow<SAMRecord>>(
    targetSample: &str,
    reads: &mut Vec<R>,
    readsHeader: &SAMFileHeader,
) -> HtsResult<()> {
    // GATK populates the entire rejection set before touching the region.
    // Since equal records agree on RG, a per-position decision is equivalent
    // without hashing read bases, qualities and auxiliary attributes.
    let mut keep = Vec::with_capacity(reads.len());
    for read in reads.iter() {
        let sample = readsHeader
            .getReadGroup(read_group(read.borrow())?)
            .and_then(|rg| rg.getSample())
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    concat!(
                        "Cannot invoke \"String.equals(Object)\" because the return value of ",
                        "\"org.broadinstitute.hellbender.utils.read.ReadUtils.getSampleName(",
                        "org.broadinstitute.hellbender.utils.read.GATKRead, ",
                        "htsjdk.samtools.SAMFileHeader)\" is null"
                    ),
                )
            })?;
        keep.push(sample == targetSample);
    }
    let mut keep = keep.into_iter();
    reads.retain(|_| keep.next().expect("one decision per original read"));
    Ok(())
}

/// Events from the padded span. Ordinary HC discards split events to the
/// left of the active span. Ramped HC keeps them, as well as right flanks.
pub(crate) fn eventsForRegion<'a>(
    lowerBound: Option<i32>,
    features: impl IntoIterator<Item = &'a VariantContext>,
    forceCallFiltered: bool,
) -> HtsResult<Vec<Event>> {
    let mut givenAlleles = Vec::new();
    for vc in features {
        if forceCallFiltered || !vc.isFiltered() {
            let events = splitVariantContextToEvents(vc, false, BEST_MATCH_TO_ORIGINAL, false)?;
            givenAlleles.extend(
                events
                    .into_iter()
                    .filter(|event| lowerBound.is_none_or(|start| event.getStart() >= start)),
            );
        }
    }
    Ok(givenAlleles)
}

pub enum RegionDecision {
    /// Mutect2 cleans pairs before evaluating activity. The given events
    /// cover the whole padded interval and are not germline priors.
    AssembleSomatic { givenAlleles: Vec<Event> },
    NoCalls,
    ReferenceModelForNoVariation {
        VCpriors: Vec<VariantContext>,
    },
    Assemble {
        VCpriors: Vec<VariantContext>,
        givenAlleles: Vec<Event>,
    },
}

pub struct RegionPreparation<'a> {
    pub span: &'a SimpleInterval,
    pub isActive: bool,
    pub readsHeader: &'a SAMFileHeader,
    pub sampleNameToUse: Option<&'a str>,
    pub justDetermineActiveRegions: bool,
    pub forceCallFiltered: bool,
}

impl RegionPreparation<'_> {
    /// Supply lazy feature queries. A missing prior or alleles argument
    /// gives an empty vector without consulting a reader.
    pub fn prepareCallRegion<R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        alleles: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
    ) -> HtsResult<RegionDecision> {
        self.prepareWithBound(reads, supportVariants, alleles, Some(self.span.getStart()))
    }

    pub(crate) fn prepareWithBound<R: Borrow<SAMRecord>>(
        &self,
        reads: &mut Vec<R>,
        supportVariants: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        alleles: impl FnOnce() -> HtsResult<Vec<VariantContext>>,
        lowerBound: Option<i32>,
    ) -> HtsResult<RegionDecision> {
        if self.justDetermineActiveRegions {
            return Ok(RegionDecision::NoCalls);
        }
        let VCpriors = supportVariants()?;
        if let Some(sample) = self.sampleNameToUse {
            removeReadsFromAllSamplesExcept(sample, reads, self.readsHeader)?;
        }
        if !self.isActive {
            return Ok(RegionDecision::ReferenceModelForNoVariation { VCpriors });
        }
        let givenAlleles = eventsForRegion(lowerBound, &alleles()?, self.forceCallFiltered)?;
        if givenAlleles.is_empty() && reads.is_empty() {
            return Ok(RegionDecision::ReferenceModelForNoVariation { VCpriors });
        }
        Ok(RegionDecision::Assemble {
            VCpriors,
            givenAlleles,
        })
    }
}
