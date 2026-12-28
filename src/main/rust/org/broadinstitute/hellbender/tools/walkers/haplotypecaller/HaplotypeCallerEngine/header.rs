//! Header construction after resolving HC arguments and sample selection.
//! Block boundaries, MIN_DP and END are added later by GVCFWriter.
#![allow(non_snake_case)]
use crate::{
    dragstr_variant_context_annotations,
    failure::{Failure, HtsResult},
    gatk_variant_context_utils_native::createVCFWriter,
    gatk_vcf_constants::*,
    gatk_vcf_header_lines_native::{getFilterLine, getFormatLine, getInfoLine},
    genotype_assignment_method::GenotypeAssignmentMethod,
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    gvcf_writer_native::GVCFWriter,
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_confidence_model::native::getVCFHeaderLines,
    variant_annotator_engine_native::{
        reads::{AnnotationPlan, GenotypeAnnotation},
        InfoFieldAnnotation,
    },
    variant_walker_base_native::{internal, writerError},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    writer::{Options, VariantContextWriter},
    VariantContext,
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
    let mut lines = readAnnotationDescriptions(
        &annotations,
        emitReferenceConfidence,
        !disableToolDefaultAnnotations,
        false,
    )?;
    // HaplotypeCaller.makeVariantAnnotations adds HaplotypeFilteringAnnotation
    // even if all optional annotations were disabled.
    if args.filterAlleles {
        for key in [HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY] {
            lines.push(getInfoLine(key)?.into());
        }
    }
    if emitReferenceConfidence {
        lines.push(getFormatLine(STRAND_BIAS_BY_SAMPLE_KEY)?.into());
    }
    Ok(lines)
}

impl AnnotationPlan {
    pub fn descriptions(&self, raw: bool) -> HtsResult<Vec<VCFMetadataLine>> {
        readAnnotationDescriptions(
            &self.infoAnnotations,
            raw,
            self.genotypeAnnotations.contains(&GenotypeAnnotation::DepthPerAlleleBySample),
            self.genotypeAnnotations.contains(&GenotypeAnnotation::StrandBiasBySample),
        )
    }
}

fn readAnnotationDescriptions(
    info: &[InfoFieldAnnotation],
    raw: bool,
    alleleDepths: bool,
    keepSB: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    // HC declares DP unconditionally in makeVCFHeader.
    let mut lines = getVCFAnnotationDescriptionsWithGenotypes(
        info,
        raw,
        GenotypeAnnotations { alleleDepths, ..Default::default() },
    )?;
    if raw {
        // GenotypeGVCFs can emit both raw and final items. HC requests
        // only getRawDescriptions. AS_QualByDepth explicitly returns the
        // final AS_QD line even though its annotateRawData is empty.
        lines.retain(|line| !matches!(
            line.getID(),
            Some(VCFConstants::RMS_MAPPING_QUALITY_KEY | AS_RMS_MAPPING_QUALITY_KEY
                | AS_BASE_QUAL_RANK_SUM_KEY | AS_MAP_QUAL_RANK_SUM_KEY
                | AS_READ_POS_RANK_SUM_KEY | AS_FISHER_STRAND_KEY
                | AS_STRAND_ODDS_RATIO_KEY)
        ));
    }
    if keepSB {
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

/// A single output stays open for the whole traversal. Only GVCF mode
/// combines calls into blocks, including across assembly-region boundaries.
pub enum HaplotypeCallerWriter {
    Direct(Box<dyn VariantContextWriter>),
    Blocks(GVCFWriter<Box<dyn VariantContextWriter>>),
}

impl HaplotypeCallerWriter {
    pub fn writeHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        match self {
            Self::Direct(w) => w.writeHeader(header).map_err(writerError),
            Self::Blocks(w) => w.writeHeader(header),
        }
    }

    pub fn setHeader(&mut self, header: &mut VCFHeader) -> HtsResult<()> {
        match self {
            Self::Direct(w) => w.setHeader(header).map_err(writerError),
            Self::Blocks(w) => w.setHeader(header),
        }
    }

    pub fn add(&mut self, vc: VariantContext) -> HtsResult<()> {
        match self {
            Self::Direct(w) => w.add(vc).map_err(writerError),
            Self::Blocks(w) => w.add(vc),
        }
    }

    pub fn checkError(&self) -> bool {
        match self {
            Self::Direct(w) => w.checkError(),
            Self::Blocks(w) => w.checkError(),
        }
    }

    pub fn close(&mut self) -> HtsResult<()> {
        match self {
            Self::Direct(w) => w.close().map_err(writerError),
            Self::Blocks(w) => w.close(),
        }
    }
}

/// Call inside gvcf_writer_native::withCompression and close in that scope.
/// As in the original, the underlying output is opened before GQ validation.
#[allow(clippy::too_many_arguments)]
pub fn makeVCFWriter(
    outputVCF: &std::path::Path,
    readsDictionary: SAMSequenceDictionary,
    createOutputVariantIndex: bool,
    createOutputVariantMD5: bool,
    sitesOnlyMode: bool,
    emitReferenceConfidence: ReferenceConfidenceMode,
    GVCFGQBands: &[i32],
    floorBlocks: bool,
    warn: impl FnOnce(&str),
) -> HtsResult<HaplotypeCallerWriter> {
    let options = [
        createOutputVariantIndex.then_some(Options::INDEX_ON_THE_FLY),
        sitesOnlyMode.then_some(Options::DO_NOT_WRITE_GENOTYPES),
    ];
    let writer = createVCFWriter(
        outputVCF,
        Some(readsDictionary),
        createOutputVariantMD5,
        options.into_iter().flatten(),
        warn,
    )?;
    if emitReferenceConfidence == ReferenceConfidenceMode::GVCF {
        GVCFWriter::new(writer, GVCFGQBands, floorBlocks)
            .map(HaplotypeCallerWriter::Blocks)
            .map_err(malformedBands)
    } else {
        Ok(HaplotypeCallerWriter::Direct(writer))
    }
}

fn malformedBands(error: Failure) -> Failure {
    let Some(detail) = error.1.strip_prefix("java.lang.IllegalArgumentException: ") else {
        return error;
    };
    // Barclay receives the exception message without the diagnostic location.
    let message = detail.split_once("\nRust source: ").map_or(detail, |(msg, _)| msg);
    Failure(1, format!("Argument GQBands has a bad value: are malformed: {message}"))
}

pub fn writeHeader(
    vcfWriter: &mut HaplotypeCallerWriter,
    sequenceDictionary: &SAMSequenceDictionary,
    sampleSet: &[&str],
    defaultToolHeaderLines: Vec<VCFMetadataLine>,
    annotationDescriptions: Vec<VCFMetadataLine>,
    hcArgs: &HeaderArguments,
) -> HtsResult<()> {
    let mut header = makeVCFHeader(
        sequenceDictionary, sampleSet, defaultToolHeaderLines, annotationDescriptions, hcArgs,
    )?;
    vcfWriter.writeHeader(&mut header)
}
