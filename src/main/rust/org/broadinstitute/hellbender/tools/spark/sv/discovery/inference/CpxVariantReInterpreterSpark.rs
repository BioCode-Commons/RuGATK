//! Extract simple events from an existing GATK-SV complex variant VCF.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_multi_spark_source::ReferenceMultiSparkSource,
    sv_discover_from_local_assembly_contig_alignments_spark::DiscoveryOptions,
    sv_discovery_input_metadata::{
        DiscoverVariantsFromContigAlignmentsArgumentCollection as Args, SvDiscoveryInputMetaData,
    },
    sv_segmented_cpx_variant_simple_variant_extractor::extractInPartitions,
    sv_vcf_writer::writeVCF,
    variant_walker::native::user,
    variants_spark_source::VariantsSparkSource,
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, SAMRecord},
    variant::vcf::VCFMetadataLine,
};
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec as Spec;

pub fn requiresReference() -> bool {
    true
}

pub fn requiresReads() -> bool {
    true
}

pub fn getDefaultReadFilters() -> [fn(&SAMRecord) -> bool; 1] {
    [crate::read_walker_native::mapped]
}

pub(crate) const ARGUMENTS: [Spec<'static>; 2] = [
    Spec::new("cpx-vcf", "", false, false).required(),
    Spec::new("prefix-out-vcf", "", false, false).required(),
];
pub(crate) const DECLARATIONS: &[(&str, Option<&str>)] =
    &[("cpx-vcf", None), ("prefix-out-vcf", None)];

/// The Spark tool supplies the merged header and the mapped reads. As in
/// the original, this stage uses the CPX header dictionary when writing,
/// and the alignment dictionary when interpreting each complex event.
#[allow(clippy::too_many_arguments)]
pub fn runTool<F>(
    headerForReads: &SAMFileHeader,
    reference: &ReferenceMultiSparkSource<'_, F>,
    getReads: impl FnOnce() -> HtsResult<Vec<SAMRecord>>,
    discoverStageArgs: &Args,
    options: &DiscoveryOptions<'_>,
    nonCanonicalChromosomeNamesFile: Option<&str>,
    complexVCF: &str,
    derivedSimpleVCFPrefix: &str,
    defaultToolVCFHeaderLines: &[VCFMetadataLine],
    logger: Option<&dyn Fn(&str)>,
) -> HtsResult<()> {
    // This tool shares the discovery arguments, but does not validate the
    // assembly stage parameters or load the optional CNV calls.
    let metadata = SvDiscoveryInputMetaData::new(
        discoverStageArgs,
        nonCanonicalChromosomeNamesFile,
        derivedSimpleVCFPrefix.to_owned(),
        None,
        None,
        None,
        None,
        headerForReads,
        reference,
        defaultToolVCFHeaderLines,
        logger,
    )?;
    let (complexVariants, vcfHeader) =
        VariantsSparkSource::getParallelVariantContextsWithHeader(complexVCF)?;
    let assemblyRawAlignments = getReads()?;
    let extract = extractInPartitions(
        &complexVariants,
        &metadata,
        &assemblyRawAlignments,
        options.truthVCF,
        options.truthIntervalPadding,
        Some(options.numPartitions),
    )?;
    drop(assemblyRawAlignments);
    drop(complexVariants);
    let dictionary = vcfHeader
        .getSequenceDictionary()
        .map_err(user)?
        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
    let (one, multi) = extract.intoCalls();
    let mut log = |message: &str| {
        if let Some(log) = logger {
            log(message);
        }
    };
    for (calls, suffix) in [(one, "_1_seg.vcf"), (multi, "_multi_seg.vcf")] {
        writeVCF(
            calls,
            &format!("{derivedSimpleVCFPrefix}{suffix}"),
            &dictionary,
            defaultToolVCFHeaderLines.iter().cloned(),
            if logger.is_some() {
                Some(&mut log)
            } else {
                None
            },
        )?;
    }
    Ok(())
}
