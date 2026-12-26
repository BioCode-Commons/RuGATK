//! VariantAnnotator for INFO and FORMAT fields in a traversal without reads.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::integer,
    chromosome_counts_native as counts,
    failure::{Failure, HtsResult},
    gatk_vcf_header_lines_native::getInfoLine,
    pedigree_annotation_native::PedigreeAnnotation,
    possible_de_novo::PossibleDeNovo,
    reference_context_native::ReferenceContext,
    transmitted_singleton as singletons,
    variant_walker::native::user,
    variant_walker_base_native::{internal, run_cli_with_plugins, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::HtsPath,
    variant::{
        variantcontext::{writer::VariantContextWriter, VariantContext as VC, VariantContextBuilder as Builder},
        vcf::{VCFContigHeaderLine, VCFHeader, VCFHeaderFields, VCFMetadataLine as Line, VCFStandardHeaderLines},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec as Spec, ParsedArguments};
use std::{ffi::OsStr, process::ExitCode};

#[path = "VariantAnnotation.rs"]
mod variant_annotation;
#[path = "InfoFieldAnnotation.rs"]
mod info_field_annotation;
#[path = "SampleList/native.rs"]
mod sample_list;
#[path = "ReferenceBases/native.rs"]
mod reference_bases;
#[path = "GenotypeSummaries/native.rs"]
mod genotype_summaries;
use info_field_annotation::InfoFieldAnnotation;
#[path = "VariantOverlapAnnotator/native.rs"]
mod variant_overlap_annotator;
pub(crate) use variant_overlap_annotator::VariantOverlapAnnotator;

#[path = "flow/FlowAnnotatorBase/native.rs"]
mod flow_annotator_base;
#[path = "flow/GcContent/native.rs"]
mod gc_content;
#[path = "flow/IndelClassify.rs"]
mod indel_classify;
#[path = "flow/IndelLength.rs"]
mod indel_length;

#[path = "GenotypeAnnotation.rs"]
mod genotype_annotation;
#[path = "AllelePseudoDepth.rs"]
pub mod allele_pseudo_depth;
#[path = "AlleleFraction/native.rs"]
mod allele_fraction;
use genotype_annotation::{GenotypeAnnotation, annotateGenotypes};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("dbsnp", "D", false, false).taggable(),
    Spec::new("comparison", "comp", false, true).taggable(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("dirichlet-prior-pseudo-count", "", false, false),
    Spec::new("dirichlet-keep-prior-in-count", "", true, false),
    Spec::new("pseudo-count-weight-decay-rate", "", false, false),
    Spec::new("annotation", "A", false, true),
    Spec::new("annotations-to-exclude", "AX", false, true),
    Spec::new("pedigree", "ped", false, false),
    Spec::new("founder-id", "", false, true),
    Spec::new("denovo-parent-gq-threshold", "", false, false),
    Spec::new("denovo-depth-threshold", "", false, false),
];

struct VariantAnnotator {
    pedigree: PedigreeAnnotation,
    annotations: Vec<Box<dyn InfoFieldAnnotation>>,
    genotypes: Vec<Box<dyn GenotypeAnnotation>>,
    deNovo: Option<PossibleDeNovo>,
    singleton: bool,
    chromosomeCounts: bool,
}

impl VariantAnnotator {
    fn makeVariantAnnotations(args: &ParsedArguments<'_>) -> HtsResult<Self> {
        let names = args.values("annotation");
        let omitted = args.values("annotations-to-exclude");
        let requested = |key: &str| names.iter().any(|s| s == key);
        let mut genotypes: Vec<Box<dyn GenotypeAnnotation>> = Vec::new();
        if requested("AlleleFraction") {
            genotypes.push(Box::new(allele_fraction::AlleleFraction));
        }
        if let Some(pd) = allele_pseudo_depth::AllelePseudoDepth::new(args, requested("AllelePseudoDepth"))? {
            genotypes.push(Box::new(pd));
        }
        let parent = "denovo-parent-gq-threshold";
        let depth = "denovo-depth-threshold";
        let parse = |key: &str| args.get(key).map(|v| integer(key, v)).transpose();
        let parentGQThreshold = parse(parent)?.unwrap_or(20);
        let depthThreshold = parse(depth)?.unwrap_or(0);
        let deNovo = requested("PossibleDeNovo").then_some(PossibleDeNovo { parentGQThreshold, depthThreshold });
        let singleton = requested("TransmittedSingleton");
        for key in [parent, depth] {
            if args.has(key) && deNovo.is_none() {
                return Err(Failure(1, format!("Argument \"/{key}\" is only valid when the argument \"PossibleDeNovo\" is specified")));
            }
        }
        for (i, name) in names.iter().enumerate() {
            if names[..i].contains(name) {
                return Err(Failure(1, format!("Illegal argument value: The annotation(s) are enabled more than once: {name}")));
            }
            if omitted.contains(name) {
                return Err(Failure(1, format!("The annotation(s): {name} are both enabled and disabled")));
            }
        }
        for name in names.iter().chain(omitted) {
            if !matches!(name.as_str(), "PossibleDeNovo" | "TransmittedSingleton" | "ChromosomeCounts"
                    | "SampleList" | "ReferenceBases" | "GenotypeSummaries"
                    | "IndelClassify" | "IndelLength" | "GcContent"
                    | "AlleleFraction" | "AllelePseudoDepth") {
                return Err(Failure(1, format!("Unrecognized annotation name: {name}")));
            }
        }
        if !singleton && deNovo.is_none() && (args.has("pedigree") || args.has("founder-id")) {
            return Err(Failure(1, "Pedigree argument \"pedigree\" or \"founder-id\" was specified without a pedigree annotation being requested, (eg: InbreedingCoeff, ExcessHet, PossibleDeNovo, TransmittedSingleton))".into()));
        }
        for name in omitted {
            eprintln!("WARN  GATKAnnotationPluginDescriptor - Disabled annotation ({name}) is not enabled by this tool");
        }
        let pedigree = PedigreeAnnotation::new(args.get("pedigree"));
        for name in names {
            if matches!(name.as_str(), "PossibleDeNovo" | "TransmittedSingleton") && (args.has("pedigree") || args.has("founder-id")) {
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
        Ok(Self { deNovo, singleton, chromosomeCounts: requested("ChromosomeCounts"), pedigree, annotations, genotypes })
    }

    fn onTraversalStart(&self, args: &ParsedArguments, walker: &VariantWalkerBase, context: Option<&ReferenceContext>, overlaps: &VariantOverlapAnnotator) -> HtsResult<VCFHeader> {
        let input = walker.getHeaderForVariants();
        let mut lines = Vec::new();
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
        } else {
            lines.retain(|l| !matches!(l, Line::Contig(_)) && l.getKey() != "reference");
            if let Some(dictionary) = walker.getBestAvailableSequenceDictionary() {
                for record in dictionary.getSequences() {
                    let mut fields = VCFHeaderFields::new();
                    fields.insert("ID", record.getSequenceName().ok_or("Unnamed contig")?);
                    fields.insert("length", record.getSequenceLength().to_string());
                    lines.push(VCFContigHeaderLine::fromFields(fields, record.getSequenceIndex()).map_err(internal)?.into());
                }
            }
        }
        VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec()).map_err(internal)
    }

    fn annotateContext(&mut self, vc: VC, mut reference: Option<&mut ReferenceContext>) -> HtsResult<VC> {
        // The upstream builder validates the original genotypes even when
        // the annotation returns no changes. Decoding before writing is
        // observable on records with trailing missing FORMAT fields.
        vc.getGenotypes().decode().map_err(internal)?;
        let vc = annotateGenotypes(vc, &mut self.genotypes)?;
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

    fn apply(&mut self, vc: VC, mut context: Option<&mut ReferenceContext>, writer: &mut dyn VariantContextWriter, overlaps: &mut VariantOverlapAnnotator) -> HtsResult<()> {
        if let Some(reference) = context.as_deref_mut() {
            let bases = reference.getBases(vc.getContig(), vc.getStart(), vc.getEnd())?;
            if bases.first().is_some_and(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')) {
                return writer.add(vc).map_err(writerError);
            }
        }
        let annotated = self.annotateContext(vc, context)?;
        writer.add(overlaps.annotateOverlaps(annotated)?).map_err(writerError)
    }
}

fn execute(args: &ParsedArguments, mut tool: VariantAnnotator) -> HtsResult<()> {
    let mut tracks = VariantOverlapAnnotator::tracks(args)?;
    let (mut walker, mut reference) = VariantWalkerBase::newWithReference(args, &mut tracks)?;
    let mut overlaps = VariantOverlapAnnotator::new(args, tracks)?;
    let header = tool.onTraversalStart(args, &walker, reference.as_ref(), &overlaps)?;
    let mut writer = walker.createVCFWriter(args)?;
    let result = writer.writeHeader(&header).map_err(writerError)
        .and_then(|_| walker.traverse(|vc| tool.apply(vc, reference.as_mut(), &mut *writer, &mut overlaps)));
    let close = writer.close().map_err(internal);
    result?;
    close?;
    if let Some(reference) = reference { reference.close()?; }
    overlaps.close()?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli_with_plugins(args, OPTIONS, VariantAnnotator::makeVariantAnnotations, execute)
}
