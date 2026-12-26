//! VQSR header declarations shared with VariantRecalibrator.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_vcf_constants::*, variant_walker_base_native::internal};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFFilterHeaderLine, VCFHeaderLineCount, VCFHeaderLineType, VCFInfoHeaderLine, VCFMetadataLine,
    VCFStandardHeaderLines,
};

fn add(lines: &mut Vec<VCFMetadataLine>, line: VCFMetadataLine) {
    if !lines.contains(&line) {
        lines.push(line);
    }
}
pub(crate) fn addVQSRStandardHeaderLines(lines: &mut Vec<VCFMetadataLine>) -> HtsResult<()> {
    use VCFHeaderLineType::{Flag, Float, String};
    add(
        lines,
        VCFStandardHeaderLines::getInfoLine("END")
            .map_err(internal)?
            .clone()
            .into(),
    );
    for (key,count,kind,description) in [
        (VQS_LOD_KEY,1,Float,"Log odds of being a true variant versus being false under the trained gaussian mixture model"),
        (CULPRIT_KEY,1,String,"The annotation which was the worst performing in the Gaussian mixture model, likely the reason why the variant was filtered out"),
        (POSITIVE_LABEL_KEY,0,Flag,"This variant was used to build the positive training set of good variants"),
        (NEGATIVE_LABEL_KEY,0,Flag,"This variant was used to build the negative training set of bad variants"),
    ] {
        add(lines,VCFInfoHeaderLine::new(key,count,kind,description).map_err(internal)?.into());
    }
    add(
        lines,
        VCFFilterHeaderLine::new(
            "PASS",
            "Site contains at least one allele that passes filters",
        )
        .map_err(internal)?
        .into(),
    );
    Ok(())
}

pub(crate) fn addAlleleSpecificVQSRHeaderLines(lines: &mut Vec<VCFMetadataLine>) -> HtsResult<()> {
    for (key,description) in [
        (AS_FILTER_STATUS_KEY,"Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles."),
        (AS_CULPRIT_KEY,"For each alt allele, the annotation which was the worst performing in the Gaussian mixture model, likely the reason why the variant was filtered out"),
        (AS_VQS_LOD_KEY,"For each alt allele, the log odds of being a true variant versus being false under the trained gaussian mixture model"),
    ] {
        add(lines,VCFInfoHeaderLine::new(key,VCFHeaderLineCount::A,VCFHeaderLineType::String,description).map_err(internal)?.into());
    }
    Ok(())
}
