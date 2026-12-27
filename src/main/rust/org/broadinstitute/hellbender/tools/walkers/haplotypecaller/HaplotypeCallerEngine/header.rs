//! Header construction after resolving HC arguments and sample selection.
//! Block boundaries, MIN_DP and END are added later by GVCFWriter.
#![allow(non_snake_case)]
use crate::{
    dragstr_variant_context_annotations,
    failure::HtsResult,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines_native::{getFilterLine, getFormatLine, getInfoLine},
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    reference_confidence_model::native::getVCFHeaderLines,
    variant_annotator_engine_native::InfoFieldAnnotation,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::vcf::{
        VCFConstants, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType,
        VCFMetadataLine, VCFStandardHeaderLines,
    },
};

/// The writer receives the final flags, e.g. after physical phasing is
/// disabled for non-diploid samples. The sample set is already selected.
pub struct HeaderArguments {
    pub annotateDiscovered: bool,
    pub supportVariants: bool,
    pub doNotRunPhysicalPhasing: bool,
    pub flowAssemblyCollapseHKerSize: i32,
    pub filterAlleles: bool,
    pub emitReferenceConfidence: bool,
    pub dragstrParams: bool,
    pub genotypeAssignmentMethod: GenotypeAssignmentMethod,
}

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
        for key in [HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY] {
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

pub fn makeVCFHeader(
    sequenceDictionary: &SAMSequenceDictionary,
    sampleSet: &[&str],
    defaultToolHeaderLines: Vec<VCFMetadataLine>,
    annotationDescriptions: Vec<VCFMetadataLine>,
    hcArgs: &HeaderArguments,
) -> HtsResult<VCFHeader> {
    let mut lines = defaultToolHeaderLines;
    if hcArgs.annotateDiscovered {
        lines.push(getInfoLine(NUMBER_OF_DISCOVERED_ALLELES_KEY)?.into());
    }
    lines.extend(annotationDescriptions);
    for name in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
        lines.push(getInfoLine(name)?.into());
    }
    for name in [
        VCFConstants::GENOTYPE_KEY,
        VCFConstants::GENOTYPE_QUALITY_KEY,
        VCFConstants::DEPTH_KEY,
        VCFConstants::GENOTYPE_PL_KEY,
    ] {
        lines.push(
            VCFStandardHeaderLines::getFormatLine(name)
                .map_err(internal)?
                .clone()
                .into(),
        );
    }
    if hcArgs.supportVariants {
        for name in [
            VCFConstants::ALLELE_COUNT_KEY,
            VCFConstants::ALLELE_FREQUENCY_KEY,
            VCFConstants::ALLELE_NUMBER_KEY,
        ] {
            lines.push(
                VCFStandardHeaderLines::getInfoLine(name)
                    .map_err(internal)?
                    .clone()
                    .into(),
            );
        }
        lines.push(getFormatLine(PHRED_SCALED_POSTERIORS_KEY)?.into());
        lines.push(getInfoLine(GENOTYPE_PRIOR_KEY)?.into());
    }
    if !hcArgs.doNotRunPhysicalPhasing {
        lines.push(getFormatLine(HAPLOTYPE_CALLER_PHASING_ID_KEY)?.into());
        lines.push(getFormatLine(HAPLOTYPE_CALLER_PHASING_GT_KEY)?.into());
        lines.push(
            VCFStandardHeaderLines::getFormatLine(VCFConstants::PHASE_SET_KEY)
                .map_err(internal)?
                .clone()
                .into(),
        );
    }
    lines.push(getFilterLine(LOW_QUAL_FILTER_NAME)?.into());
    if hcArgs.flowAssemblyCollapseHKerSize > 0 || hcArgs.flowAssemblyCollapseHKerSize == -1 {
        lines.push(getInfoLine(EXT_COLLAPSED_KEY)?.into());
    }
    if hcArgs.filterAlleles {
        lines.push(getInfoLine(POSSIBLE_FP_ADJACENT_TP_KEY)?.into());
    }
    if hcArgs.emitReferenceConfidence {
        lines.extend(getVCFHeaderLines()?);
    }
    if hcArgs.dragstrParams {
        lines.extend(dragstr_variant_context_annotations::vcfHeaderLines()?);
    }
    if hcArgs.genotypeAssignmentMethod == GenotypeAssignmentMethod::USE_POSTERIOR_PROBABILITIES {
        for (key, text) in [
            (
                VCFConstants::GENOTYPE_POSTERIORS_KEY,
                "genotype posterior in Phred Scale",
            ),
            (GENOTYPE_PRIOR_KEY, "genotype priors in Phred Scale"),
        ] {
            lines.push(
                VCFFormatHeaderLine::new(
                    key,
                    VCFHeaderLineCount::G,
                    VCFHeaderLineType::Float,
                    text,
                )
                .map_err(internal)?
                .into(),
            );
        }
    }
    let mut header = VCFHeader::fromMetaDataAndSamples(
        lines,
        sampleSet.iter().copied().map(str::to_owned).collect(),
    )
    .map_err(internal)?;
    header
        .setSequenceDictionary(sequenceDictionary)
        .map_err(internal)?;
    Ok(header)
}
