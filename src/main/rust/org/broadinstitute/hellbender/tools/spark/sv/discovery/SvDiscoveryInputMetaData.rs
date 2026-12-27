//! Local references for the discovery metadata shared by Spark tasks.
//! The sequence dictionary comes from the reads, even with a 2bit reference.
#![allow(non_snake_case)]
pub use crate::{
    structural_variation_discovery_arguments::DiscoverVariantsFromContigAlignmentsArgumentCollection,
    sv_read_metadata::ReadMetadata,
};
use crate::{
    evidence_target_link::EvidenceTargetLink,
    failure::HtsResult,
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    sv_annotation_utils::{getCanonicalChromosomes, getSampleId},
    sv_interval::SVInterval,
    sv_vcf_reader::LabeledSVIntervalTree,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMSequenceDictionary},
    variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};
use rupicard_jdk::java::util::linked_hash_set::LinkedHashSet;

pub struct ReferenceData<'s, 'p, F> {
    canonicalChromosomesBroadcast: LinkedHashSet<&'s str>,
    referenceBroadcast: &'s ReferenceMultiSparkSource<'p, F>,
    referenceSequenceDictionaryBroadcast: &'s SAMSequenceDictionary,
}

impl<'s, 'p, F> ReferenceData<'s, 'p, F> {
    pub fn getCanonicalChromosomesBroadcast(&self) -> &LinkedHashSet<&'s str> {
        &self.canonicalChromosomesBroadcast
    }
    pub fn getReferenceBroadcast(&self) -> &'s ReferenceMultiSparkSource<'p, F> {
        self.referenceBroadcast
    }
    pub fn getReferenceSequenceDictionaryBroadcast(&self) -> &'s SAMSequenceDictionary {
        self.referenceSequenceDictionaryBroadcast
    }
}

pub struct SampleSpecificData<'s> {
    sampleId: Option<&'s str>,
    readMetadata: Option<&'s ReadMetadata>,
    headerBroadcast: &'s SAMFileHeader,
    cnvCallsBroadcast: Option<&'s LabeledSVIntervalTree<VariantContext>>,
    evidenceTargetLinks: Option<&'s mut PairedStrandedIntervalTree<EvidenceTargetLink>>,
    assembledIntervals: Option<&'s [SVInterval]>,
}

impl<'s> SampleSpecificData<'s> {
    pub fn getSampleId(&self) -> Option<&'s str> { self.sampleId }
    pub fn getReadMetadata(&self) -> Option<&'s ReadMetadata> { self.readMetadata }
    pub fn getHeaderBroadcast(&self) -> &'s SAMFileHeader { self.headerBroadcast }
    pub fn getCnvCallsBroadcast(&self) -> Option<&'s LabeledSVIntervalTree<VariantContext>> {
        self.cnvCallsBroadcast
    }
    pub fn getEvidenceTargetLinks(&mut self) -> Option<&mut PairedStrandedIntervalTree<EvidenceTargetLink>> {
        self.evidenceTargetLinks.as_deref_mut()
    }
    pub fn getAssembledIntervals(&self) -> Option<&'s [SVInterval]> { self.assembledIntervals }
}

pub struct SvDiscoveryInputMetaData<'s, 'p, F> {
    referenceData: ReferenceData<'s, 'p, F>,
    sampleSpecificData: SampleSpecificData<'s>,
    discoverStageArgs: &'s DiscoverVariantsFromContigAlignmentsArgumentCollection,
    defaultToolVCFHeaderLines: &'s [VCFMetadataLine],
    toolLogger: Option<&'s dyn Fn(&str)>,
    outputPath: String,
}

impl<'s, 'p, F> SvDiscoveryInputMetaData<'s, 'p, F> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        discoverStageArgs: &'s DiscoverVariantsFromContigAlignmentsArgumentCollection,
        nonCanonicalChromosomeNamesFile: Option<&str>,
        outputPath: String,
        readMetadata: Option<&'s ReadMetadata>,
        assembledIntervals: Option<&'s [SVInterval]>,
        evidenceTargetLinks: Option<&'s mut PairedStrandedIntervalTree<EvidenceTargetLink>>,
        cnvCallsBroadcast: Option<&'s LabeledSVIntervalTree<VariantContext>>,
        headerForReads: &'s SAMFileHeader,
        reference: &'s ReferenceMultiSparkSource<'p, F>,
        defaultToolVCFHeaderLines: &'s [VCFMetadataLine],
        toolLogger: Option<&'s dyn Fn(&str)>,
    ) -> HtsResult<Self> {
        let sequenceDictionary = headerForReads.getSequenceDictionary();
        let canonicalChromosomesBroadcast =
            getCanonicalChromosomes(nonCanonicalChromosomeNamesFile, sequenceDictionary)?;
        let sampleId = getSampleId(headerForReads)?;
        Ok(Self {
            referenceData: ReferenceData {
                canonicalChromosomesBroadcast,
                referenceBroadcast: reference,
                referenceSequenceDictionaryBroadcast: sequenceDictionary,
            },
            sampleSpecificData: SampleSpecificData {
                sampleId, readMetadata, headerBroadcast: headerForReads, cnvCallsBroadcast,
                evidenceTargetLinks, assembledIntervals,
            },
            discoverStageArgs, defaultToolVCFHeaderLines, toolLogger, outputPath,
        })
    }

    pub fn getReferenceData(&self) -> &ReferenceData<'s, 'p, F> { &self.referenceData }
    pub fn getSampleSpecificData(&self) -> &SampleSpecificData<'s> { &self.sampleSpecificData }
    pub fn getSampleSpecificDataMut(&mut self) -> &mut SampleSpecificData<'s> { &mut self.sampleSpecificData }
    pub fn getDiscoverStageArgs(&self) -> &'s DiscoverVariantsFromContigAlignmentsArgumentCollection {
        self.discoverStageArgs
    }
    pub fn getToolLogger(&self) -> Option<&'s dyn Fn(&str)> { self.toolLogger }
    pub fn getOutputPath(&self) -> &str { &self.outputPath }
    pub fn getDefaultToolVCFHeaderLines(&self) -> &'s [VCFMetadataLine] { self.defaultToolVCFHeaderLines }
    pub fn updateOutputPath(&mut self, newOutputPath: String) { self.outputPath = newOutputPath; }
}
