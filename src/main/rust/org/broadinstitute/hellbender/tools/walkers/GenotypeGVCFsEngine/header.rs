//! GenotypeGVCFs header for the native germline path.
#![allow(non_snake_case)]

use crate::{
    chromosome_counts_native,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        AS_FISHER_STRAND_KEY, AS_INBREEDING_COEFFICIENT_KEY, AS_QUAL_BY_DEPTH_KEY,
        AS_RAW_RMS_MAPPING_QUALITY_KEY, AS_RMS_MAPPING_QUALITY_KEY, AS_SB_TABLE_KEY,
        AS_STRAND_ODDS_RATIO_KEY,
        BASE_QUAL_RANK_SUM_KEY, EXCESS_HET_KEY, FISHER_STRAND_KEY,
        INBREEDING_COEFFICIENT_KEY, MAP_QUAL_RANK_SUM_KEY, NUMBER_OF_DISCOVERED_ALLELES_KEY,
        QUAL_BY_DEPTH_KEY, RAW_GENOTYPE_COUNT_KEY, RAW_MAPPING_QUALITY_WITH_DEPTH_KEY,
        READ_POS_RANK_SUM_KEY, STRAND_ODDS_RATIO_KEY,
    },
    genotype_gvcfs_engine_native,
    variant_annotator_engine_native::InfoFieldAnnotation,
};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFConstants, VCFHeader, VCFHeaderLineCount, VCFHeaderLineType as Type, VCFInfoHeaderLine,
    VCFMetadataLine, VCFStandardHeaderLines,
};

fn error(e: impl ToString) -> Failure {
    Failure(3, e.to_string())
}

fn standardInfo(key: &str) -> HtsResult<VCFMetadataLine> {
    Ok(VCFStandardHeaderLines::getInfoLine(key)
        .map_err(error)?
        .clone()
        .into())
}

#[derive(Clone, Copy, Default)]
pub(crate) struct GenotypeAnnotations {
    pub(crate) alleleDepths: bool,
    pub(crate) sampleDepth: bool,
    pub(crate) keepSB: bool,
    pub(crate) asStrandBias: bool,
    pub(crate) tandemRepeat: bool,
    pub(crate) baseQuality: bool,
    pub(crate) fragmentDepth: bool,
    pub(crate) fragmentLength: bool,
    pub(crate) mappingQuality: bool,
    pub(crate) orientationBias: bool,
    pub(crate) readPosition: bool,
    pub(crate) assemblyComplexity: bool,
    pub(crate) haplotypeFiltering: bool,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    pub(crate) flow: crate::variant_annotator::flow_annotator_base::window::Selection,
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    pub(crate) extra: crate::variant_annotator::no_likelihoods::Selection,
}

/// VariantAnnotatorEngine.getVCFAnnotationDescriptions(false), in the
/// resolved plugin order. GATK-specific definitions mirror the 4.7.0.0
/// GATKVCFHeaderLines registry, whose current Rust accessor requires JNI.
pub(crate) fn getVCFAnnotationDescriptions(
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    getVCFAnnotationDescriptionsWithGenotypes(annotations, keepCombined,
        GenotypeAnnotations { alleleDepths: true, ..Default::default() })
}

pub(crate) fn getVCFAnnotationDescriptionsWithGenotypes(
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
    genotypes: GenotypeAnnotations,
) -> HtsResult<Vec<VCFMetadataLine>> {
    use InfoFieldAnnotation::*;
    let mut lines = Vec::with_capacity(annotations.len() + 4);
    let mut strandTable = false;
    for &annotation in annotations {
        let line = match annotation {
            #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
            IndelClassify | IndelLength => {
                use crate::gatk_vcf_constants::{FLOW_INDEL_CLASSIFY, FLOW_INDEL_LENGTH};
                let key = if matches!(annotation, IndelLength) { FLOW_INDEL_LENGTH } else { FLOW_INDEL_CLASSIFY };
                lines.push(crate::gatk_vcf_header_lines_native::getInfoLine(key)?.into());
                continue;
            }
            ASInbreedingCoeff => VCFInfoHeaderLine::new(
                AS_INBREEDING_COEFFICIENT_KEY, VCFHeaderLineCount::A, Type::Float,
                "Allele-specific inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation",
            ),
            ASRMSMappingQuality => {
                if keepCombined {
                    lines.push(VCFInfoHeaderLine::new(
                        AS_RAW_RMS_MAPPING_QUALITY_KEY, 1, Type::String,
                        "Allele-specfic raw data for RMS Mapping Quality",
                    ).map_err(error)?.into());
                }
                VCFInfoHeaderLine::new(
                    AS_RMS_MAPPING_QUALITY_KEY, VCFHeaderLineCount::A, Type::Float,
                    "Allele-specific RMS Mapping Quality",
                )
            }
            ASBaseQualityRankSumTest | ASMappingQualityRankSumTest | ASReadPosRankSumTest => {
                let test = annotation.asRankSum().unwrap();
                let (description, raw) = test.descriptions();
                if keepCombined {
                    lines.push(VCFInfoHeaderLine::new(
                        test.getPrimaryRawKey(), 1, Type::String, raw,
                    ).map_err(error)?.into());
                }
                VCFInfoHeaderLine::new(test.getKeyNames()[0], VCFHeaderLineCount::A, Type::Float, description)
            }
            ASFisherStrand | ASStrandOddsRatio => {
                if keepCombined && !strandTable {
                    strandTable = true;
                    lines.push(VCFInfoHeaderLine::new(
                        AS_SB_TABLE_KEY, 1, Type::String,
                        "Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.",
                    ).map_err(error)?.into());
                }
                let (key, description) = if annotation == ASFisherStrand {
                    (AS_FISHER_STRAND_KEY, "allele specific phred-scaled p-value using Fisher's exact test to detect strand bias of each alt allele")
                } else {
                    (AS_STRAND_ODDS_RATIO_KEY, "Allele specific strand Odds Ratio of 2x|Alts| contingency table to detect allele specific strand bias")
                };
                VCFInfoHeaderLine::new(key, VCFHeaderLineCount::A, Type::Float, description)
            }
            BaseQualityRankSumTest => VCFInfoHeaderLine::new(
                BASE_QUAL_RANK_SUM_KEY, 1, Type::Float,
                "Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities",
            ),
            ChromosomeCounts => {
                for &key in chromosome_counts_native::getKeyNames() {
                    lines.push(standardInfo(key)?);
                }
                continue;
            }
            Coverage => {
                lines.push(standardInfo(VCFConstants::DEPTH_KEY)?);
                continue;
            }
            ExcessHet => VCFInfoHeaderLine::new(
                EXCESS_HET_KEY, 1, Type::Float,
                "Phred-scaled p-value for exact test of excess heterozygosity",
            ),
            FisherStrand => VCFInfoHeaderLine::new(
                FISHER_STRAND_KEY, 1, Type::Float,
                "Phred-scaled p-value using Fisher's exact test to detect strand bias",
            ),
            InbreedingCoeff => VCFInfoHeaderLine::new(
                INBREEDING_COEFFICIENT_KEY, 1, Type::Float,
                "Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation",
            ),
            MappingQualityRankSumTest => VCFInfoHeaderLine::new(
                MAP_QUAL_RANK_SUM_KEY, 1, Type::Float,
                "Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities",
            ),
            ReadPosRankSumTest => VCFInfoHeaderLine::new(
                READ_POS_RANK_SUM_KEY, 1, Type::Float,
                "Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias",
            ),
            StrandOddsRatio => VCFInfoHeaderLine::new(
                STRAND_ODDS_RATIO_KEY, 1, Type::Float,
                "Symmetric Odds Ratio of 2x2 contingency table to detect strand bias",
            ),
            RMSMappingQuality => {
                if keepCombined {
                    lines.push(VCFInfoHeaderLine::new(
                        RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, 2, Type::Integer,
                        "Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.",
                    ).map_err(error)?.into());
                }
                lines.push(standardInfo(VCFConstants::RMS_MAPPING_QUALITY_KEY)?);
                continue;
            }
            // Both AS_QualByDepth and RawGtCount return the same raw and
            // finalized descriptions. Java's LinkedHashSet retains one copy.
            ASQualByDepth => VCFInfoHeaderLine::new(
                AS_QUAL_BY_DEPTH_KEY, VCFHeaderLineCount::A, Type::Float,
                "Allele-specific Variant Confidence/Quality by Depth",
            ),
            QualByDepth => VCFInfoHeaderLine::new(
                QUAL_BY_DEPTH_KEY, 1, Type::Float, "Variant Confidence/Quality by Depth",
            ),
            RawGtCount => VCFInfoHeaderLine::new(
                RAW_GENOTYPE_COUNT_KEY, 3, Type::Integer,
                "Counts of genotypes w.r.t. the reference allele in the following order: 0/0, 0/*, */*, i.e. all alts lumped together; for use in calculating excess heterozygosity",
            ),
        };
        lines.push(line.map_err(error)?.into());
    }
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    for key in genotypes.flow.getKeyNames() {
        lines.push(crate::gatk_vcf_header_lines_native::getInfoLine(key)?.into());
    }
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    genotypes.extra.getDescriptions(&mut lines)?;
    // The joint tools never supply read or fragment likelihoods. The
    // corresponding annotations still declare their INFO/FORMAT fields,
    // so existing values can survive merging and allele subsetting.
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    {
        use crate::gatk_vcf_constants::*;
        use crate::gatk_vcf_header_lines_native::{getFormatLine, getInfoLine};
        for (enabled, key) in [
            (genotypes.asStrandBias && !strandTable, AS_SB_TABLE_KEY),
            (genotypes.baseQuality, MEDIAN_BASE_QUALITY_KEY),
            (genotypes.fragmentLength, MEDIAN_FRAGMENT_LENGTH_KEY),
            (genotypes.mappingQuality, MEDIAN_MAPPING_QUALITY_KEY),
            (genotypes.readPosition, MEDIAN_READ_POSITON_KEY),
            (genotypes.tandemRepeat, STR_PRESENT_KEY),
            (genotypes.tandemRepeat, REPEAT_UNIT_KEY),
            (genotypes.tandemRepeat, REPEATS_PER_ALLELE_KEY),
        ] {
            if enabled { lines.push(getInfoLine(key)?.into()); }
        }
        if genotypes.keepSB {
            lines.push(getFormatLine(STRAND_BIAS_BY_SAMPLE_KEY)?.into());
        }
        // VariantAnnotatorEngine.addInfoAnnotations/annotateGenotypes skip
        // jumbo likelihood computations for both of these VCF-only tools.
        use crate::gatk_annotation_registry::annotation::{JumboInfoAnnotation, JumboGenotypeAnnotation};
        use crate::variant_annotator::VariantAnnotation;
        for (enabled, annotation) in [
            (genotypes.assemblyComplexity, JumboInfoAnnotation::AssemblyComplexity),
            (genotypes.haplotypeFiltering, JumboInfoAnnotation::HaplotypeFilteringAnnotation),
        ] {
            if enabled { lines.extend(annotation.getDescriptions()?); }
        }
        for (enabled, annotation) in [
            (genotypes.fragmentDepth, JumboGenotypeAnnotation::FragmentDepthPerAlleleBySample),
            (genotypes.orientationBias, JumboGenotypeAnnotation::OrientationBiasReadCounts),
        ] {
            if enabled { lines.extend(annotation.getDescriptions()?); }
        }
    }
    // FORMAT descriptions follow INFO in simple-class-name order. Both
    // are registered even for tools which pass null read likelihoods.
    for (enabled, key) in [
        (genotypes.alleleDepths, VCFConstants::GENOTYPE_ALLELE_DEPTHS),
        (genotypes.sampleDepth, VCFConstants::DEPTH_KEY),
    ] {
        if enabled {
            lines.push(VCFStandardHeaderLines::getFormatLine(key)
                .map_err(error)?.clone().into());
        }
    }
    Ok(lines)
}

pub fn setupVCFWriter(
    input: &VCFHeader,
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
    alleleDepths: bool,
    annotateDiscovered: bool,
    defaultToolVCFHeaderLines: Vec<VCFMetadataLine>,
) -> HtsResult<VCFHeader> {
    let genotypes = GenotypeAnnotations { alleleDepths, ..Default::default() };
    setupVCFWriterWithDbsnp(input, annotations, keepCombined, genotypes, annotateDiscovered,
        defaultToolVCFHeaderLines, false)
}

pub(crate) fn setupVCFWriterWithDbsnp(
    input: &VCFHeader,
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
    genotypes: GenotypeAnnotations,
    annotateDiscovered: bool,
    defaultToolVCFHeaderLines: Vec<VCFMetadataLine>,
    dbsnp: bool,
) -> HtsResult<VCFHeader> {
    let descriptions = getVCFAnnotationDescriptionsWithGenotypes(annotations, keepCombined, genotypes)?;
    // GenotypingEngine.getAppropriateVCFInfoHeaders only tests NDA. The
    // allele-specific flag controls call attributes. The shared writer adds
    // AS_QUAL and AS_RAW_QUAL_APPROX only when keepCombined is enabled.
    let genotypingHeaders: Option<VCFMetadataLine> = if annotateDiscovered {
        Some(VCFInfoHeaderLine::new(
            NUMBER_OF_DISCOVERED_ALLELES_KEY, 1, Type::Integer,
            "Number of alternate alleles discovered (but not necessarily genotyped) at this site",
        ).map_err(error)?.into())
    } else {
        None
    };
    genotype_gvcfs_engine_native::setupVCFWriter(
        input,
        defaultToolVCFHeaderLines,
        descriptions,
        genotypingHeaders,
        keepCombined,
        dbsnp,
    )
}
