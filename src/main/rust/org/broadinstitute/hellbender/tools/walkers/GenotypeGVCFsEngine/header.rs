//! GenotypeGVCFs header for StandardAnnotation, optionally AS_QualByDepth
//! and RawGtCount, for the germline path without dbSNP.
#![allow(non_snake_case)]

use crate::{
    chromosome_counts_native,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{
        AS_QUAL_BY_DEPTH_KEY, BASE_QUAL_RANK_SUM_KEY, EXCESS_HET_KEY, FISHER_STRAND_KEY,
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

/// VariantAnnotatorEngine.getVCFAnnotationDescriptions(false), in the
/// resolved plugin order. GATK-specific definitions mirror the 4.7.0.0
/// GATKVCFHeaderLines registry, whose current Rust accessor requires JNI.
pub(crate) fn getVCFAnnotationDescriptions(
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    use InfoFieldAnnotation::*;
    let mut lines = Vec::with_capacity(annotations.len() + 4);
    for &annotation in annotations {
        let line = match annotation {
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
    // DepthPerAlleleBySample is the sole standard genotype annotation.
    // FORMAT descriptions follow the INFO descriptions, even without reads.
    lines.push(
        VCFStandardHeaderLines::getFormatLine(VCFConstants::GENOTYPE_ALLELE_DEPTHS)
            .map_err(error)?
            .clone()
            .into(),
    );
    Ok(lines)
}

pub fn setupVCFWriter(
    input: &VCFHeader,
    annotations: &[InfoFieldAnnotation],
    keepCombined: bool,
    annotateDiscovered: bool,
    defaultToolVCFHeaderLines: Vec<VCFMetadataLine>,
) -> HtsResult<VCFHeader> {
    let descriptions = getVCFAnnotationDescriptions(annotations, keepCombined)?;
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
        false,
    )
}
