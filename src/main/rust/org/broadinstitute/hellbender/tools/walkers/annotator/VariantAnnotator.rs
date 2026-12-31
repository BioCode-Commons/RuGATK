//! VariantAnnotator for INFO and FORMAT fields in a traversal without reads.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    chromosome_counts_native as counts,
    failure::{Failure, HtsResult},
    gatk_annotation_plugin_native as descriptor,
    gatk_vcf_header_lines_native::getInfoLine,
    genotype_gvcfs_header_native::{getVCFAnnotationDescriptionsWithGenotypes, GenotypeAnnotations},
    main_program::ToolUsage,
    pedigree_annotation_native::PedigreeAnnotation,
    possible_de_novo::PossibleDeNovo,
    reference_context_native::ReferenceContext,
    transmitted_singleton as singletons,
    variant_annotator_engine_native::{InfoFieldAnnotation as StandardInfo, VariantAnnotatorEngine},
    variant_walker::native::user,
    variant_walker_base_native::{internal, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    variant::{
        variantcontext::{writer::VariantContextWriter, VariantContext as VC, VariantContextBuilder as Builder},
        vcf::{VCFHeader, VCFMetadataLine as Line, VCFStandardHeaderLines},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments};
use std::{ffi::OsStr, process::ExitCode};

#[path = "VariantAnnotation.rs"]
mod variant_annotation;
pub(crate) use variant_annotation::VariantAnnotation;
#[path = "VariantAnnotatorEngine/NoLikelihoods.rs"]
pub(crate) mod no_likelihoods;
#[path = "UniqueAltReadCount.rs"]
mod unique_alt_read_count;
#[path = "InfoFieldAnnotation.rs"]
mod info_field_annotation;
#[path = "SampleList.rs"]
mod sample_list;
#[path = "ReferenceBases/native.rs"]
mod reference_bases;
#[path = "GenotypeSummaries.rs"]
mod genotype_summaries;
use info_field_annotation::InfoFieldAnnotation;
pub(crate) use crate::variant_overlap_annotator_native::VariantOverlapAnnotator;

#[path = "flow/FlowAnnotatorBase.rs"]
pub(crate) mod flow_annotator_base;
#[path = "flow/GcContent.rs"]
mod gc_content;
#[path = "flow/IndelClassify.rs"]
mod indel_classify;
#[path = "flow/IndelLength.rs"]
mod indel_length;

#[path = "GenotypeAnnotation.rs"]
mod genotype_annotation;
#[path = "AllelePseudoDepth.rs"]
pub mod allele_pseudo_depth;
#[path = "AlleleFraction.rs"]
mod allele_fraction;
use genotype_annotation::{GenotypeAnnotation, annotateGenotypes};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("dbsnp", "D", false, false).taggable(),
    Spec::new("comparison", "comp", false, true).taggable(),
    // Requiredness is checked after descriptor validation in parseArguments.
    Spec::new("output", "O", false, false),
    Spec::new("dirichlet-prior-pseudo-count", "", false, false),
    Spec::new("dirichlet-keep-prior-in-count", "", true, false),
    Spec::new("pseudo-count-weight-decay-rate", "", false, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("annotation-group", "G", false, true),
    Spec::new("disable-tool-default-annotations", "disable-tool-default-annotations", true, false),
    Spec::new("enable-all-annotations", "", true, false),
    Spec::new("assembly-complexity-reference-mode", "", true, false),
    Spec::new("allow-old-rms-mapping-quality-annotation-data", "", true, false),
    Spec::new("pedigree", "ped", false, false),
    Spec::new("founder-id", "founder-id", false, true),
    Spec::new("denovo-parent-gq-threshold", "", false, false),
    Spec::new("denovo-depth-threshold", "", false, false),
];

const REFERENCE_PADDING: i32 = 100;

struct VariantAnnotator {
    pedigree: PedigreeAnnotation,
    annotations: Vec<Box<dyn InfoFieldAnnotation>>,
    genotypes: Vec<Box<dyn GenotypeAnnotation>>,
    deNovo: Option<PossibleDeNovo>,
    singleton: bool,
    chromosomeCounts: bool,
    standard: Vec<StandardInfo>,
    headerOnly: no_likelihoods::Selection,
    siteAnnotations: GenotypeAnnotations,
    founders: Vec<String>,
    loadPedigreeFounders: bool,
    asMQ: crate::as_rms_mapping_quality_native::EmptyLikelihoods,
    needsGenotypeOrCustomAnnotations: bool,
}

type StandardEngine<'a> = VariantAnnotatorEngine<'a, fn(&str)>;

fn warnInbreeding(message: &str) {
    if crate::command_line_program_native::warnEnabled() {
        descriptor::warning("InbreedingCoeff", format_args!("{message}"));
    }
}

impl VariantAnnotator {
    // Barclay checks required arguments after resolving plugins. At that
    // point usage contains only the surviving owners' conditional arguments.
    fn printResolvedUsage(args: &ParsedArguments<'_>) {
        const ANNOTATIONS: &str = "Conditional Arguments for annotation:\n\n";
        const READ_FILTERS: &str = "Conditional Arguments for readFilter:\n\n";
        const OWNER: &str = "Valid only if \"";
        let usage = ToolUsage::VariantAnnotator.text();
        let Some((common, conditional)) = usage.split_once(ANNOTATIONS) else {
            return ToolUsage::VariantAnnotator.print_parse_error_usage();
        };
        let mut text = common.to_owned();
        let mut header = ANNOTATIONS;
        let annotations = conditional.split_once(READ_FILTERS).map_or(conditional, |(a, _)| a);
        for section in annotations.split(OWNER).skip(1) {
            let Some((owner, _)) = section.split_once('"') else { continue };
            if descriptor::variantArgumentAllowed(args, owner) {
                text.push_str(header);
                header = "";
                text.push_str(OWNER);
                text.push_str(section);
            }
        }
        eprintln!("{text}");
    }

    fn parseArguments(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let resolved = Self::makeVariantAnnotations(args);
        if matches!(&resolved, Err(error) if error.0 == 1) {
            ToolUsage::VariantAnnotator.print_parse_error_usage();
            return resolved;
        }
        for key in ["output", "variant"] {
            if !args.has(key) {
                Self::printResolvedUsage(args);
                return Err(Failure(1, format!("Argument {key} was missing: Argument '{key}' is required")));
            }
        }
        resolved
    }

    fn makeVariantAnnotations(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        for message in &args.warnings {
            descriptor::warnArgument(message);
        }
        let pseudo = allele_pseudo_depth::AllelePseudoDepth::new(
            args, descriptor::variantArgumentAllowed(args, "AllelePseudoDepth"),
        )?;
        let parent = "denovo-parent-gq-threshold";
        let depth = "denovo-depth-threshold";
        let parse = |key: &str| match args.get(key) {
            Some("null") => Err(Failure(1, format!(
                "Illegal argument value: Argument '{key}' is not a nullable argument type."
            ))),
            Some(raw) => integer(key, raw).map(Some),
            None => Ok(None),
        };
        let parentGQThreshold = parse(parent)?.unwrap_or(20);
        let depthThreshold = parse(depth)?.unwrap_or(0);
        for (key, owner) in [
            ("assembly-complexity-reference-mode", "AssemblyComplexity"),
            (parent, "PossibleDeNovo"),
            (depth, "PossibleDeNovo"),
            ("allow-old-rms-mapping-quality-annotation-data", "RMSMappingQuality"),
        ] {
            if args.has(key) && !descriptor::variantArgumentAllowed(args, owner) {
                return Err(Failure(1, format!("Argument \"/{key}\" is only valid when the argument \"{owner}\" is specified")));
            }
        }
        let names = descriptor::variantAnnotationNames(args)?;
        let requested = |key: &str| names.contains(&key);
        let mut standard = Vec::new();
        let mut siteAnnotations = GenotypeAnnotations::default();
        let mut headerOnly = no_likelihoods::Selection::default();
        for &name in &names {
            // Preserve the descriptor's order when the joint and standalone
            // commands use the same implementation of an INFO annotation.
            match name {
                "BaseQualityRankSumTest" => standard.push(StandardInfo::BaseQualityRankSumTest),
                // This traversal has no reads. RankSumTest.annotate returns
                // an empty map when both evidence lists are empty, leaving
                // existing INFO values intact while declaring their headers.
                "ClippingRankSumTest" | "LikelihoodRankSumTest" if !args.has("input") => {
                    headerOnly.select(name);
                }
                "Coverage" => standard.push(StandardInfo::Coverage),
                "RawGtCount" => standard.push(StandardInfo::RawGtCount),
                "TandemRepeat" => siteAnnotations.tandemRepeat = true,
                "VariantType" => { siteAnnotations.flow.select(name); }
                "ExcessHet" => standard.push(StandardInfo::ExcessHet),
                "FisherStrand" => standard.push(StandardInfo::FisherStrand),
                "InbreedingCoeff" => standard.push(StandardInfo::InbreedingCoeff),
                "MappingQualityRankSumTest" => standard.push(StandardInfo::MappingQualityRankSumTest),
                "QualByDepth" => standard.push(StandardInfo::QualByDepth),
                "RMSMappingQuality" => standard.push(StandardInfo::RMSMappingQuality),
                "ReadPosRankSumTest" => standard.push(StandardInfo::ReadPosRankSumTest),
                "StrandOddsRatio" => standard.push(StandardInfo::StrandOddsRatio),
                "PossibleDeNovo" | "TransmittedSingleton" | "ChromosomeCounts"
                | "SampleList" | "ReferenceBases" | "GenotypeSummaries"
                | "IndelClassify" | "IndelLength" | "GcContent"
                | "AlleleFraction" | "AllelePseudoDepth" | "DepthPerAlleleBySample" => (),
                _ => match crate::as_standard_annotation::MEMBERS.iter().find(|(n, _)| *n == name) {
                    Some((_, annotation)) => standard.push(*annotation),
                    None => return Err(Failure(69, format!("Native VariantAnnotator cannot yet compute annotation {name}"))),
                },
            }
        }
        let mut genotypes: Vec<Box<dyn GenotypeAnnotation>> = Vec::new();
        if requested("AlleleFraction") {
            genotypes.push(Box::new(allele_fraction::AlleleFraction));
        }
        if requested("AllelePseudoDepth") {
            let pd = match pseudo {
                Some(pd) => pd,
                None => allele_pseudo_depth::AllelePseudoDepth::new(args, true)?
                    .ok_or_else(|| internal("Missing enabled AllelePseudoDepth"))?,
            };
            genotypes.push(Box::new(pd));
        }
        let deNovo = requested("PossibleDeNovo").then_some(PossibleDeNovo { parentGQThreshold, depthThreshold });
        let singleton = requested("TransmittedSingleton");
        let stats = requested("InbreedingCoeff") || requested("ExcessHet");
        let loadPedigreeFounders = stats && args.has("pedigree");
        let founders = if loadPedigreeFounders {
            args.values("founder-id").to_vec()
        } else if stats {
            PedigreeAnnotation::orderedFounderIds(args.values("founder-id"))?
        } else {
            Vec::new()
        };
        if !stats && !singleton && deNovo.is_none() && (args.has("pedigree") || !args.values("founder-id").is_empty()) {
            return Err(Failure(1, "Pedigree argument \"pedigree\" or \"founder-id\" was specified without a pedigree annotation being requested, (eg: InbreedingCoeff, ExcessHet, PossibleDeNovo, TransmittedSingleton))".into()));
        }
        let pedigree = PedigreeAnnotation::new(args.get("pedigree"));
        for &name in &names {
            if matches!(name, "PossibleDeNovo" | "TransmittedSingleton") && (args.has("pedigree") || args.has("founder-id")) {
                pedigree.validateArgumentsWhenPedigreeRequired(name, args.has("founder-id"));
            }
        }
        let mut annotations: Vec<Box<dyn InfoFieldAnnotation>> = Vec::new();
        if requested("GcContent") {
            annotations.push(Box::new(gc_content::GcContent::default()));
        }
        if requested("IndelClassify") {
            annotations.push(Box::new(indel_classify::IndelClassify));
        }
        if requested("IndelLength") {
            annotations.push(Box::new(indel_length::IndelLength));
        }
        if requested("GenotypeSummaries") {
            annotations.push(Box::new(genotype_summaries::GenotypeSummaries::default()));
        }
        if requested("ReferenceBases") {
            annotations.push(Box::new(reference_bases::ReferenceBases));
        }
        if requested("SampleList") {
            annotations.push(Box::new(sample_list::SampleList));
        }
        let chromosomeCounts = requested("ChromosomeCounts");
        siteAnnotations.alleleDepths = requested("DepthPerAlleleBySample");
        let needsGenotypeOrCustomAnnotations = siteAnnotations.alleleDepths
            || siteAnnotations.tandemRepeat || siteAnnotations.flow.needsRef()
            || chromosomeCounts || singleton
            || deNovo.is_some() || !genotypes.is_empty() || !annotations.is_empty();
        Ok(Self {
            deNovo, singleton, chromosomeCounts, siteAnnotations,
            needsGenotypeOrCustomAnnotations, asMQ: Default::default(),
            standard, headerOnly, founders, loadPedigreeFounders, pedigree, annotations, genotypes,
        })
    }

    fn onTraversalStart(&self, args: &ParsedArguments, walker: &VariantWalkerBase, context: Option<&ReferenceContext>, overlaps: &VariantOverlapAnnotator) -> HtsResult<VCFHeader> {
        let input = walker.getHeaderForVariants();
        let mut lines = Vec::new();
        self.headerOnly.getDescriptions(&mut lines)?;
        lines.extend(getVCFAnnotationDescriptionsWithGenotypes(
            &self.standard, false, self.siteAnnotations,
        )?);
        if self.deNovo.is_some() {
            for key in PossibleDeNovo::getKeyNames() { lines.push(getInfoLine(key)?.into()); }
        }
        if self.singleton {
            for key in singletons::getKeyNames() { lines.push(getInfoLine(key)?.into()); }
        }
        if self.chromosomeCounts {
            for key in counts::getKeyNames() {
                lines.push(VCFStandardHeaderLines::getInfoLine(key).map_err(internal)?.clone().into());
            }
        }
        for annotation in &self.annotations {
            lines.extend(annotation.getDescriptions()?);
        }
        for annotation in &self.genotypes {
            lines.extend(annotation.getDescriptions()?);
        }
        overlaps.getOverlapNames(&mut lines)?;
        lines.extend(input.getMetaDataInInputOrder());
        if let Some(context) = context {
            let reference = HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
            lines = crate::vcf_utils_native::updateHeaderContigLines(lines, &reference, context.getSequenceDictionary()?, false)?;
        } else if let Some(dictionary) = walker.getBestAvailableSequenceDictionary() {
            lines = crate::vcf_utils_native::updateHeaderContigLines(lines, None, dictionary, false)?;
        } else {
            lines.retain(|l| !matches!(l, Line::Contig(_)) && l.getKey() != "reference");
        }
        VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec()).map_err(internal)
    }

    fn annotateContext(&mut self, vc: VC, mut reference: Option<&mut ReferenceContext>, standard: Option<&mut StandardEngine<'_>>) -> HtsResult<VC> {
        // The upstream builder validates the original genotypes even when
        // the annotation returns no changes. Decoding before writing is
        // observable on records with trailing missing FORMAT fields.
        vc.getGenotypes().decode().map_err(internal)?;
        // A header-only traversal still validates genotypes and subsequently
        // applies overlap tracks, but has no per-sample annotation work.
        if !self.needsGenotypeOrCustomAnnotations && standard.is_none() {
            return Ok(vc);
        }
        let site = self.siteAnnotations;
        let mut vc = annotateGenotypes(vc, &mut self.genotypes, site.alleleDepths)?;
        if site.tandemRepeat || site.flow.needsRef() {
            // VariantAnnotator.apply supplies its own expanded reference
            // interval, clipped by ReferenceContext at either contig edge.
            let start = (vc.getStart() - REFERENCE_PADDING).max(1);
            let end = vc.getEnd().saturating_add(REFERENCE_PADDING);
            if site.tandemRepeat && vc.isIndel() {
                let context = reference.as_deref_mut().ok_or_else(|| {
                    // The unbacked ReferenceContext has no bases after the leading base.
                    crate::queryname_sam::exception("java.lang.IllegalArgumentException", "1 > 0")
                })?;
                vc = crate::tandem_repeat_native::annotateWindow(context, start, end, vc)?;
            }
            if site.flow.needsRef() {
                let context = reference.as_deref_mut().ok_or_else(|| {
                    crate::queryname_sam::exception("java.lang.IllegalStateException", "-R (reference) argument must be provided")
                })?;
                vc = site.flow.annotateWindow(context, start, end, vc, None)?;
            }
        }
        // getFounderGenotypes opens the PED on first use, after the VCF
        // header has been emitted. An empty traversal never opens the file.
        if self.loadPedigreeFounders {
            self.pedigree.initializeSampleDBAndSetFounders(&mut self.founders)?;
            self.loadPedigreeFounders = false;
        }
        let vc = match standard {
            Some(engine) => engine.annotateWithEmptyLikelihoods(vc, &self.founders, &mut self.asMQ)?,
            None => vc,
        };
        let mut info = Vec::new();
        if self.deNovo.is_some() || self.singleton {
            let trios = self.pedigree.getTrios(self.singleton)?;
            if let Some(deNovo) = self.deNovo.as_ref() {
                deNovo.annotate(&vc, trios, &mut info)?;
            }
            if self.singleton { singletons::annotate(&vc, trios, &mut info)?; }
        }
        for annotation in &mut self.annotations {
            annotation.annotate(reference.as_deref_mut(), &vc, &mut info)?;
        }
        if info.is_empty() && !self.chromosomeCounts { return Ok(vc); }
        let counts = if self.chromosomeCounts { Some(counts::annotate(&vc)?) } else { None };
        let mut builder = Builder::fromOwnedVariant(vc);
        if let Some(counts) = counts {
            for (key, value) in counts { builder.attribute(key, value); }
        }
        for (key, value) in info { builder.attribute(key, value); }
        builder.makeOwned().map_err(internal)
    }

    fn apply(&mut self, vc: VC, mut context: Option<&mut ReferenceContext>, writer: &mut dyn VariantContextWriter, overlaps: &mut VariantOverlapAnnotator, standard: Option<&mut StandardEngine<'_>>) -> HtsResult<()> {
        if let Some(reference) = context.as_deref_mut() {
            let bases = reference.getBases(vc.getContig(), vc.getStart(), vc.getEnd())?;
            if bases.first().is_some_and(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')) {
                return writer.add(vc).map_err(writerError);
            }
        }
        let annotated = self.annotateContext(vc, context, standard)?;
        writer.add(overlaps.annotateOverlaps(annotated)?).map_err(writerError)
    }
}

fn execute(args: &ParsedArguments, mut tool: VariantAnnotator) -> HtsResult<()> {
    let mut tracks = VariantOverlapAnnotator::tracks(args)?;
    let (mut walker, mut reference) = VariantWalkerBase::newWithReference(args, &mut tracks)?;
    let mut overlaps = VariantOverlapAnnotator::new(args, tracks)?;
    let header = tool.onTraversalStart(args, &walker, reference.as_ref(), &overlaps)?;
    let mut writer = walker.createVCFWriter(args)?;
    // Rank sums, Coverage, RawGtCount and RMSMappingQuality contribute header lines but
    // no values when the VCF traversal has no reads. Skip them at every site.
    let mut standard = std::mem::take(&mut tool.standard);
    standard.retain(|annotation| !matches!(annotation,
        StandardInfo::BaseQualityRankSumTest | StandardInfo::MappingQualityRankSumTest
        | StandardInfo::ReadPosRankSumTest | StandardInfo::Coverage | StandardInfo::RMSMappingQuality
        | StandardInfo::ASBaseQualityRankSumTest | StandardInfo::ASMappingQualityRankSumTest
        | StandardInfo::ASReadPosRankSumTest | StandardInfo::RawGtCount
    ));
    let mut rng = crate::utils::getRandomGenerator();
    let mut engine = if standard.is_empty() { None } else {
        Some(StandardEngine {
            infoAnnotations: &standard, keepRawCombinedAnnotations: false,
            rawAnnotationsToKeep: &[], allowOlderRawKeyValues: false,
            math: crate::genotype_gvcfs_native::genotypingMath(), random: &mut rng,
            warnedInbreedingCoeff: false, warn: warnInbreeding,
        })
    };
    let result = writer.writeHeader(&header).map_err(writerError)
        .and_then(|_| walker.traverse(|vc| tool.apply(
            vc, reference.as_mut(), &mut *writer, &mut overlaps, engine.as_mut(),
        )));
    let close = writer.close().map_err(internal);
    result?;
    close?;
    if let Some(reference) = reference { reference.close()?; }
    overlaps.close()?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut options = OPTIONS.to_vec();
    options.extend(crate::variant_walker_base_native::OPTIONS.iter().copied().map(|mut option| {
        if option.name == "variant" {
            option.required = false;
        }
        option
    }));
    crate::queryname_sam::run_cli_with_usage(
        args, &options, crate::gkl_bgzf::Level::Launcher,
        Some(ToolUsage::VariantAnnotator),
        VariantAnnotator::parseArguments,
        |parsed, _, tool| crate::command_line_program_native::withVerbosity(
            parsed.get("verbosity"), || execute(parsed, tool),
        ),
    )
}
