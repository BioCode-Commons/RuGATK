//! Local output phase only. The input consists of already annotated calls.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    sv_annotation_utils::getSampleId,
    sv_discovery_input_metadata::SvDiscoveryInputMetaData,
    sv_vcf_writer::writeVCF,
};
use ruhtsjdk::htsjdk::{samtools::SAMFileHeader, variant::variantcontext::VariantContext};
use std::path::Path;

pub fn getVcfOutputPath(prefixForOutput: &str, headerForReads: &SAMFileHeader) -> HtsResult<String> {
    let path = Path::new(if prefixForOutput.is_empty() { "." } else { prefixForOutput });
    let separator = if path.exists() {
        if !path.is_dir() {
            return Err(Failure(2, format!("org.broadinstitute.hellbender.exceptions.UserException: Provided prefix for output is pointing to an existing file: {prefixForOutput}")));
        }
        if prefixForOutput.ends_with('/') { "" } else { "/" }
    } else if prefixForOutput.ends_with('/') {
        ""
    } else {
        "_"
    };
    let sampleId = getSampleId(headerForReads)?.unwrap_or("null");
    Ok(format!("{prefixForOutput}{separator}{sampleId}_inv_del_ins.vcf"))
}

/// Final writeVCF call of runTool, using the dictionary captured by the driver.
pub fn writeAnnotatedVariants<F>(
    svDiscoveryInputMetaData: &SvDiscoveryInputMetaData<'_, '_, F>,
    annotatedVariants: Vec<VariantContext>,
) -> HtsResult<()> {
    let dict = svDiscoveryInputMetaData.getReferenceData().getReferenceSequenceDictionaryBroadcast();
    let mut logger = svDiscoveryInputMetaData.getToolLogger();
    writeVCF(
        annotatedVariants,
        svDiscoveryInputMetaData.getOutputPath(),
        dict,
        svDiscoveryInputMetaData.getDefaultToolVCFHeaderLines().iter().cloned(),
        logger.as_mut().map(|sink| sink as &mut dyn FnMut(&str)),
    )
}
