//! Header selection for native library callers. This module does not
//! register a command-line tool.
#![allow(non_snake_case)]
use super::HeaderArguments;
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines_native::{getFormatLine, getInfoLine},
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    variant_annotator_engine_native::InfoFieldAnnotation,
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFConstants, VCFMetadataLine};

pub fn getStandardHaplotypeCallerAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation", "StandardHCAnnotation"]
}

/// Standard INFO and FORMAT annotations. Callers using plugins supply their
/// own resolved descriptions to makeVCFHeader instead.
pub fn standardAnnotationDescriptions(
    args: &HeaderArguments,
    disableToolDefaultAnnotations: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    let emitReferenceConfidence = args.emitReferenceConfidence;
    use InfoFieldAnnotation::*;
    let mut annotations = if disableToolDefaultAnnotations {
        Vec::new()
    } else {
        vec![
            BaseQualityRankSumTest,
            ChromosomeCounts,
            Coverage,
            ExcessHet,
            FisherStrand,
            InbreedingCoeff,
            MappingQualityRankSumTest,
            QualByDepth,
            RMSMappingQuality,
            ReadPosRankSumTest,
            StrandOddsRatio,
        ]
    };
    if emitReferenceConfidence {
        filterReferenceConfidenceAnnotations(&mut annotations);
    }
    let mut lines = getVCFAnnotationDescriptionsWithGenotypes(
        &annotations,
        emitReferenceConfidence,
        GenotypeAnnotations { alleleDepths: !disableToolDefaultAnnotations, ..Default::default() },
    )?;
    // HaplotypeCaller.makeVariantAnnotations adds HaplotypeFilteringAnnotation
    // even if all optional annotations were disabled.
    if args.filterAlleles {
        for &key in crate::haplotype_filtering_annotation::getKeyNames() {
            lines.push(getInfoLine(key)?.into());
        }
    }
    if emitReferenceConfidence {
        // The reducible MQ annotation returns only the raw description
        // when requested by HC. GenotypeGVCFs can request both.
        lines.retain(|line| line.getID() != Some(VCFConstants::RMS_MAPPING_QUALITY_KEY));
        lines.push(getFormatLine(STRAND_BIAS_BY_SAMPLE_KEY)?.into());
    }
    Ok(lines)
}

fn filterReferenceConfidenceAnnotations(info: &mut Vec<InfoFieldAnnotation>) {
    use InfoFieldAnnotation::*;
    info.retain(|a| {
        !matches!(
            a,
            ChromosomeCounts | FisherStrand | StrandOddsRatio | QualByDepth
        )
    });
}
