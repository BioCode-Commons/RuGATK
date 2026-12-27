//! Local metadata, evidence annotation and VCF output phases only.
//! The caller supplies the existing alignments' calls and evidence. This
//! module does not gather reads or perform assembly or alignment.
#![allow(non_snake_case)]
use crate::{
    annotated_variant_producer::annotateBreakpointBasedCallsWithImpreciseEvidenceLinks,
    cnv_input_reader::loadCNVCalls,
    evidence_target_link::EvidenceTargetLink,
    failure::{DetailedFailure, Failure, HtsResult},
    imprecise_variant_detector::callImpreciseDeletionFromEvidenceLinks,
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    reference_multi_spark_source::ReferenceMultiSparkSource,
    sv_annotation_utils::getSampleId,
    sv_discovery_input_metadata::{
        DiscoverVariantsFromContigAlignmentsArgumentCollection as Args,
        ReadMetadata, SvDiscoveryInputMetaData,
    },
    sv_interval::SVInterval,
    sv_vcf_reader::LabeledSVIntervalTree,
    sv_vcf_writer::writeVCF,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMFileHeader,
    variant::{variantcontext::VariantContext, vcf::VCFMetadataLine},
};
use std::path::Path;

/// Spark broadcasts the validated tree. The local driver can lend it to
/// every consumer and avoid another VCF read.
pub fn broadcastCNVCalls(
    header: &SAMFileHeader,
    cnvCallsFile: Option<&str>,
) -> HtsResult<Option<LabeledSVIntervalTree<VariantContext>>> {
    cnvCallsFile.map(|path| loadCNVCalls(Some(path), header)).transpose()
}

pub fn makeEvidenceLinkTree(
    evidenceTargetLinks: Option<Vec<EvidenceTargetLink>>,
) -> Option<PairedStrandedIntervalTree<EvidenceTargetLink>> {
    evidenceTargetLinks.map(|links| {
        let mut tree = PairedStrandedIntervalTree::new();
        for link in links {
            tree.put(link.getPairedStrandedIntervals(), link);
        }
        tree
    })
}

/// The already loaded CNV tree and paired links stay with the caller.
/// Only one level of the output path is created, just as in IOUtils.createDirectory.
#[allow(clippy::too_many_arguments)]
pub fn getSvDiscoveryInputData<'s, 'p, F>(
    variantsOutDir: &str,
    headerForReads: &'s SAMFileHeader,
    reference: &'s ReferenceMultiSparkSource<'p, F>,
    readMetadata: &'s ReadMetadata,
    assembledIntervals: &'s [SVInterval],
    evidenceTargetLinks: Option<&'s mut PairedStrandedIntervalTree<EvidenceTargetLink>>,
    cnvCallsBroadcast: Option<&'s LabeledSVIntervalTree<VariantContext>>,
    crossContigsToIgnoreFile: Option<&str>,
    discoverStageArgs: &'s Args,
    defaultToolVCFHeaderLines: &'s [VCFMetadataLine],
    localLogger: &'s dyn Fn(&str),
) -> HtsResult<SvDiscoveryInputMetaData<'s, 'p, F>> {
    let path = Path::new(if variantsOutDir.is_empty() { "." } else { variantsOutDir });
    if !path.exists() {
        std::fs::create_dir(path).map_err(|error| {
            use std::io::ErrorKind;
            // The wrapper uses the original argument, while the cause
            // is rendered by java.nio.file.Path without its trailing slash.
            let name = variantsOutDir.trim_end_matches('/');
            let cause = match error.kind() {
                ErrorKind::NotFound => format!("java.nio.file.NoSuchFileException: {name}"),
                ErrorKind::PermissionDenied => format!("java.nio.file.AccessDeniedException: {name}"),
                ErrorKind::AlreadyExists => format!("java.nio.file.FileAlreadyExistsException: {name}"),
                _ => {
                    let message = error.to_string();
                    let reason = message.split(" (os error ").next().unwrap_or(&message);
                    format!("java.nio.file.FileSystemException: {name}: {reason}")
                }
            };
            DetailedFailure(3, format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Failed to create output directory {variantsOutDir} though it does not yet exist"
            ), Some(cause))
        })?;
    }
    let separator = if variantsOutDir.ends_with('/') { "" } else { "/" };
    let sample = getSampleId(headerForReads)?.unwrap_or("null");
    let outputPrefixWithSampleName = format!("{variantsOutDir}{separator}{sample}_");
    SvDiscoveryInputMetaData::new(
        discoverStageArgs, crossContigsToIgnoreFile, outputPrefixWithSampleName,
        Some(readMetadata), Some(assembledIntervals), evidenceTargetLinks, cnvCallsBroadcast,
        headerForReads, reference, defaultToolVCFHeaderLines, Some(localLogger),
    )
}

/// Annotation consumes matching links before the remaining links are
/// evaluated. A missing link tree skips both operations. An empty tree
/// still goes through annotation, including validation and logging.
pub fn processEvidenceTargetLinks<F>(
    assemblyBasedVariants: Vec<VariantContext>,
    svDiscoveryInputMetaData: &mut SvDiscoveryInputMetaData<'_, '_, F>,
    assemblyImpreciseEvidenceOverlapUncertainty: i32,
    impreciseVariantEvidenceThreshold: i32,
    maxCallableImpreciseVariantDeletionSize: i32,
) -> HtsResult<Vec<VariantContext>> {
    let reference = svDiscoveryInputMetaData.getReferenceData();
    let refDict = reference.getReferenceSequenceDictionaryBroadcast();
    let source = reference.getReferenceBroadcast();
    let logger = svDiscoveryInputMetaData.getToolLogger();
    let sample = svDiscoveryInputMetaData.getSampleSpecificDataMut();
    let metadata = sample.getReadMetadata();
    let Some(links) = sample.getEvidenceTargetLinks() else {
        return Ok(assemblyBasedVariants);
    };
    let metadata = metadata.ok_or_else(|| Failure(69,
        "The evidence-link stage requires the original read metadata.".into()))?;
    let logger = logger.ok_or_else(|| Failure(69,
        "The evidence-link stage requires a tool logger.".into()))?;
    let mut annotatedVariants = annotateBreakpointBasedCallsWithImpreciseEvidenceLinks(
        assemblyBasedVariants, links, Some((&metadata.header, metadata.getMaxMedianFragmentSize())),
        refDict, assemblyImpreciseEvidenceOverlapUncertainty, logger,
    )?;
    let impreciseVariants = callImpreciseDeletionFromEvidenceLinks(
        links, metadata.header.getSequenceDictionary(), source, impreciseVariantEvidenceThreshold,
        maxCallableImpreciseVariantDeletionSize, logger,
    )?;
    annotatedVariants.extend(impreciseVariants);
    Ok(annotatedVariants)
}

/// The output prefix used by this driver already contains the sample ID.
pub fn writeAnnotatedVariants<F>(
    metadata: &SvDiscoveryInputMetaData<'_, '_, F>,
    annotatedVariants: Vec<VariantContext>,
) -> HtsResult<()> {
    let mut logger = metadata.getToolLogger();
    writeVCF(
        annotatedVariants,
        &format!("{}inv_del_ins.vcf", metadata.getOutputPath()),
        metadata.getReferenceData().getReferenceSequenceDictionaryBroadcast(),
        metadata.getDefaultToolVCFHeaderLines().iter().cloned(),
        logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
    )
}
