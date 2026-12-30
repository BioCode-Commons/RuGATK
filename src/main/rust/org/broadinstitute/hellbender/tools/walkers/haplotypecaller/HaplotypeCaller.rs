//! Annotation selection and headers for the HaplotypeCaller file and library drivers.
#![allow(non_snake_case)]
use super::HeaderArguments;
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines_native::{getFormatLine, getInfoLine},
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    variant_annotator_engine_native::{InfoFieldAnnotation, reads::GenotypeAnnotation},
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFConstants, VCFMetadataLine};

pub fn getStandardHaplotypeCallerAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation", "StandardHCAnnotation"]
}

/// Computations corresponding to the two default HC annotation groups.
/// Reference confidence always requests per-sample strand counts, including
/// when optional tool defaults have been disabled.
pub struct OrdinaryAnnotationSelection {
    pub info: Vec<InfoFieldAnnotation>,
    pub genotypes: Vec<GenotypeAnnotation>,
    pub useRawAnnotations: bool,
}

pub fn standardCallAnnotations(
    emitReferenceConfidence: bool,
    disableToolDefaultAnnotations: bool,
) -> OrdinaryAnnotationSelection {
    use InfoFieldAnnotation::*;
    let mut info = if disableToolDefaultAnnotations {
        Vec::new()
    } else {
        vec![
            BaseQualityRankSumTest, ChromosomeCounts, Coverage, ExcessHet,
            FisherStrand, InbreedingCoeff, MappingQualityRankSumTest, QualByDepth,
            RMSMappingQuality, ReadPosRankSumTest, StrandOddsRatio,
        ]
    };
    let mut genotypes = if disableToolDefaultAnnotations {
        Vec::new()
    } else {
        vec![GenotypeAnnotation::DepthPerAlleleBySample, GenotypeAnnotation::DepthPerSampleHC]
    };
    if emitReferenceConfidence {
        filterReferenceConfidenceAnnotations(&mut info);
        genotypes.push(GenotypeAnnotation::StrandBiasBySample);
    }
    OrdinaryAnnotationSelection {info, genotypes, useRawAnnotations: emitReferenceConfidence}
}

/// Resolve named annotations using both HC default groups. A discovered
/// plugin without a connected read-backed computation is an explicit gap.
pub(super) fn resolveCallAnnotations(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments<'_>,
    emitReferenceConfidence: bool,
) -> HtsResult<OrdinaryAnnotationSelection> {
    use InfoFieldAnnotation::*;
    let names = crate::gatk_annotation_plugin_native::annotationNamesWithDefaults(
        args, getStandardHaplotypeCallerAnnotationGroups(),
    )?;
    let mut info = Vec::new();
    let mut genotypes = Vec::new();
    for name in names {
        let annotation = match name {
            "AS_RMSMappingQuality" => ASRMSMappingQuality,
            "BaseQualityRankSumTest" => BaseQualityRankSumTest,
            "ChromosomeCounts" => ChromosomeCounts,
            "Coverage" => Coverage,
            "ExcessHet" => ExcessHet,
            "FisherStrand" => FisherStrand,
            "InbreedingCoeff" => InbreedingCoeff,
            "MappingQualityRankSumTest" => MappingQualityRankSumTest,
            "QualByDepth" => QualByDepth,
            "RMSMappingQuality" => RMSMappingQuality,
            "RawGtCount" => RawGtCount,
            "ReadPosRankSumTest" => ReadPosRankSumTest,
            "StrandOddsRatio" => StrandOddsRatio,
            "DepthPerAlleleBySample" => {genotypes.push(GenotypeAnnotation::DepthPerAlleleBySample);continue;}
            "DepthPerSampleHC" => {genotypes.push(GenotypeAnnotation::DepthPerSampleHC);continue;}
            "StrandBiasBySample" => {genotypes.push(GenotypeAnnotation::StrandBiasBySample);continue;}
            other => return Err(crate::failure::Failure(69, format!(
                "Native HaplotypeCaller read annotation {other} is not yet connected."
            ))),
        };
        info.push(annotation);
    }
    if emitReferenceConfidence {
        filterReferenceConfidenceAnnotations(&mut info);
        if !genotypes.contains(&GenotypeAnnotation::StrandBiasBySample) {
            genotypes.push(GenotypeAnnotation::StrandBiasBySample);
        }
    }
    Ok(OrdinaryAnnotationSelection {info, genotypes, useRawAnnotations: emitReferenceConfidence})
}

pub(super) fn resolvedAnnotationDescriptions(
    args: &HeaderArguments, selection: &OrdinaryAnnotationSelection,
) -> HtsResult<Vec<VCFMetadataLine>> {
    let mut lines = getVCFAnnotationDescriptionsWithGenotypes(
        &selection.info, selection.useRawAnnotations,
        GenotypeAnnotations {
            alleleDepths: selection.genotypes.contains(&GenotypeAnnotation::DepthPerAlleleBySample),
            sampleDepth: selection.genotypes.contains(&GenotypeAnnotation::DepthPerSampleHC),
            ..Default::default()
        },
    )?;
    if args.filterAlleles {
        for &key in crate::haplotype_filtering_annotation::getKeyNames() {
            lines.push(getInfoLine(key)?.into());
        }
    }
    if args.emitReferenceConfidence {
        lines.retain(|line| !matches!(line.getID(), Some(VCFConstants::RMS_MAPPING_QUALITY_KEY | AS_RMS_MAPPING_QUALITY_KEY)));
    }
    if selection.genotypes.contains(&GenotypeAnnotation::StrandBiasBySample) {
        lines.push(getFormatLine(STRAND_BIAS_BY_SAMPLE_KEY)?.into());
    }
    Ok(lines)
}

/// Standard INFO and FORMAT annotations. Callers using plugins supply their
/// own resolved descriptions to makeVCFHeader instead.
pub fn standardAnnotationDescriptions(
    args: &HeaderArguments,
    disableToolDefaultAnnotations: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    let emitReferenceConfidence = args.emitReferenceConfidence;
    let annotations = standardCallAnnotations(emitReferenceConfidence, disableToolDefaultAnnotations).info;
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
