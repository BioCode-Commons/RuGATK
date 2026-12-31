//! Mutect2 metadata shared by ordinary and reference-confidence output.
use super::{emitReferenceConfidence, M2ArgumentCollection};
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines_native::{getFormatLine, getInfoLine},
    reference_confidence_model::native::getVCFHeaderLines,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::vcf::{
        VCFConstants, VCFHeader, VCFHeaderLine, VCFMetadataLine, VCFStandardHeaderLines,
    },
};

pub const TUMOR_SAMPLE_KEY_IN_VCF_HEADER: &str = "tumor_sample";
pub const NORMAL_SAMPLE_KEY_IN_VCF_HEADER: &str = "normal_sample";
const STANDARD_MUTECT_INFO_FIELDS: &[&str] = &[
    NORMAL_LOG_10_ODDS_KEY,
    TUMOR_LOG_10_ODDS_KEY,
    NORMAL_ARTIFACT_LOG_10_ODDS_KEY,
    EVENT_COUNT_IN_REGION_KEY,
    EVENT_COUNT_IN_HAPLOTYPE_KEY,
    IN_PON_KEY,
    POPULATION_AF_KEY,
    GERMLINE_QUAL_KEY,
    CONTAMINATION_QUAL_KEY,
    SEQUENCING_QUAL_KEY,
    POLYMERASE_SLIPPAGE_QUAL_KEY,
    READ_ORIENTATION_QUAL_KEY,
    STRAND_QUAL_KEY,
    ORIGINAL_CONTIG_MISMATCH_KEY,
    N_COUNT_KEY,
    AS_UNIQUE_ALT_READ_SET_COUNT_KEY,
];

pub fn standardAnnotationDescriptions() -> HtsResult<Vec<VCFMetadataLine>> {
    M2ArgumentCollection::default().annotationDescriptions()
}
impl M2ArgumentCollection {
    pub(crate) fn annotationDescriptions(&self) -> HtsResult<Vec<VCFMetadataLine>> {
        let mut descriptions = Vec::new();
        for (annotation, key) in [
            ("OrientationBiasReadCounts", F1R2_KEY),
            ("OrientationBiasReadCounts", F2R1_KEY),
            ("FragmentDepthPerAlleleBySample", FRAGMENT_ALLELE_DEPTHS),
            ("StrandBiasBySample", STRAND_BIAS_BY_SAMPLE_KEY),
        ] {
            if self.usesAnnotation(annotation) {
                descriptions.push(getFormatLine(key)?.into());
            }
        }
        for (annotation, key) in [
            ("AS_StrandBiasMutectAnnotation", AS_SB_TABLE_KEY),
            ("BaseQuality", MEDIAN_BASE_QUALITY_KEY),
            ("FragmentLength", MEDIAN_FRAGMENT_LENGTH_KEY),
            ("MappingQuality", MEDIAN_MAPPING_QUALITY_KEY),
            ("ReadPosition", MEDIAN_READ_POSITON_KEY),
            ("TandemRepeat", REPEATS_PER_ALLELE_KEY),
            ("TandemRepeat", REPEAT_UNIT_KEY),
            ("TandemRepeat", STR_PRESENT_KEY),
        ] {
            if self.usesAnnotation(annotation) {
                descriptions.push(getInfoLine(key)?.into());
            }
        }
        if self.usesAnnotation("Coverage") {
            descriptions.push(
                VCFStandardHeaderLines::getInfoLine(VCFConstants::DEPTH_KEY)
                    .map_err(internal)?
                    .clone()
                    .into(),
            );
        }
        Ok(descriptions)
    }
}

pub fn makeVCFHeader(
    dictionary: &SAMSequenceDictionary,
    samples: &[&str],
    args: &M2ArgumentCollection,
    toolLines: Vec<VCFMetadataLine>,
    annotationLines: Vec<VCFMetadataLine>,
) -> HtsResult<VCFHeader> {
    let mut lines:Vec<VCFMetadataLine>=vec![VCFHeaderLine::new("MutectVersion","2.2").map_err(internal)?.into(),VCFHeaderLine::new("filtering_status","Warning: unfiltered Mutect 2 calls.  Please run FilterMutectCalls to remove false positives.").map_err(internal)?.into()];
    lines.extend(annotationLines);
    lines.extend(toolLines);
    for &key in STANDARD_MUTECT_INFO_FIELDS {
        lines.push(getInfoLine(key)?.into());
    }
    for key in [
        VCFConstants::GENOTYPE_KEY,
        VCFConstants::GENOTYPE_ALLELE_DEPTHS,
        VCFConstants::GENOTYPE_QUALITY_KEY,
        VCFConstants::DEPTH_KEY,
        VCFConstants::GENOTYPE_PL_KEY,
        VCFConstants::PHASE_SET_KEY,
    ] {
        lines.push(
            VCFStandardHeaderLines::getFormatLine(key)
                .map_err(internal)?
                .clone()
                .into(),
        );
    }
    for key in [
        ALLELE_FRACTION_KEY,
        HAPLOTYPE_CALLER_PHASING_ID_KEY,
        HAPLOTYPE_CALLER_PHASING_GT_KEY,
    ] {
        lines.push(getFormatLine(key)?.into());
    }
    for &name in samples {
        let key = if args.isTumorSample(name) {
            TUMOR_SAMPLE_KEY_IN_VCF_HEADER
        } else {
            NORMAL_SAMPLE_KEY_IN_VCF_HEADER
        };
        lines.push(VCFHeaderLine::new(key, name).map_err(internal)?.into());
    }
    if emitReferenceConfidence(args) {
        lines.extend(getVCFHeaderLines()?);
        lines.push(getFormatLine(TUMOR_LOG_10_ODDS_KEY)?.into());
    }
    let mut h = VCFHeader::fromMetaDataAndSamples(
        lines,
        samples.iter().copied().map(str::to_owned).collect(),
    )
    .map_err(internal)?;
    h.setSequenceDictionary(dictionary).map_err(internal)?;
    Ok(h)
}
