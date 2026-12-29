//! ReblockGVCF for a single sample across one or more non-overlapping shards.
#![allow(non_snake_case)]
use crate::{
    allele_subsetting_utils::native::subsettedPLIndices,
    command_line_program_native::warnEnabled,
    failure::{Failure, HtsResult},
    gatk_annotation_plugin_native::warning,
    genotype_gvcfs_header_native::GenotypeAnnotations,
    multi_variant_walker_native::MultiVariantWalker,
    queryname_sam::exception,
    reblocking_gvcf_writer_native::ReblockingGVCFWriter,
    reblocking_options::ReblockingOptions,
    reference_context_native::ReferenceContext,
    variant_annotator_engine_native::InfoFieldAnnotation,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, Allele, GenotypeBuilder, VariantContext,
        VariantContextBuilder as Builder,
    },
    vcf::VCFHeader,
};

#[path = "ReblockGVCF/native_annotations.rs"]
mod native_annotations;
#[path = "ReblockGVCF/native_cli.rs"]
mod native_cli;
#[path = "ReblockGVCF/native_engine.rs"]
mod native_engine;
#[path = "ReblockGVCF/native_genotypes.rs"]
mod native_genotypes;
#[path = "ReblockGVCF/native_header.rs"]
mod native_header;
#[path = "ReblockGVCF/native_subset.rs"]
mod native_subset;
#[path = "ReblockGVCF/native_variants.rs"]
mod native_variants;

use native_annotations::subsetAnnotationsIfNecessary;
pub(crate) use native_cli::run_os;
use native_engine::ReblockEngine;
use native_genotypes::{
    element, error, genotype, getGenotypePosteriorsOtherwiseLikelihoods, isMonomorphicCallWithAlts,
    lowQualVariantToGQ0HomRef, secondSmallestMinusSmallest, shouldBeReblocked,
};
use native_variants::cleanUpHighQualityVariant;

/// Inputs to reblocking and optional single-sample regenotyping.
#[derive(Default)]
pub struct Options {
    pub dropLowQuals: bool,
    pub genotypeArgs:
        crate::genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection<
            'static,
        >,
    pub floorBlocks: bool,
    pub rgqThreshold: f64,
    pub treeScoreThreshold: f64,
    pub annotationsToKeep: Vec<String>,
    pub formatAnnotationsToRemove: Vec<String>,
    pub doQualApprox: bool,
    pub allowMissingHomRefData: bool,
    pub keepAllAlts: bool,
    pub keepFilters: bool,
    pub addFiltersToFormatField: bool,
    pub posteriorsKey: Option<String>,
}
pub const DEFAULT_GQ_BANDS: &[i32] = &[20, 100];
pub fn useVariantAnnotations() -> bool {
    true
}
pub fn requiresReference() -> bool {
    true
}
pub fn getDefaultVariantAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation", "AS_StandardAnnotation"]
}

struct ReblockGVCF<'a> {
    vcfWriter: ReblockingGVCFWriter<'a>,
    reference: &'a mut ReferenceContext,
    genotypingEngine: ReblockEngine,
    options: Options,
    alleleBasedLengthAnnots: Vec<String>,
    annotations: Vec<InfoFieldAnnotation>,
    genotypes: GenotypeAnnotations,
}

#[allow(clippy::too_many_arguments)]
fn run_native(
    walker: &mut MultiVariantWalker,
    reference: &mut ReferenceContext,
    writer: &mut dyn VariantContextWriter,
    mut header: VCFHeader,
    options: Options,
    bands: Vec<i32>,
    alleleBasedLengthAnnots: Vec<String>,
    annotations: Vec<InfoFieldAnnotation>,
    genotypes: GenotypeAnnotations,
    genotypingEngine: ReblockEngine,
) -> HtsResult<()> {
    let settings = ReblockingOptions::new(
        options.dropLowQuals, options.allowMissingHomRefData, options.rgqThreshold,
    );
    let vcfWriter = ReblockingGVCFWriter::new(writer, &bands, options.floorBlocks, settings)
        .map_err(|msg| Failure(2, format!("Bad input: GQBands are malformed: {msg}")))?;
    let mut tool = ReblockGVCF {
        vcfWriter, reference, genotypingEngine, options, alleleBasedLengthAnnots, annotations, genotypes,
    };
    let result = tool.vcfWriter.writeHeader(&mut header)
        .and_then(|_| walker.traverseWithName(|source, variant| tool.apply(variant, source)));
    result.and(tool.vcfWriter.close())
}

pub(crate) fn isHomRefBlock(vc: &VariantContext) -> bool {
    vc.getAlternateAlleles() == [Allele::NON_REF_ALLELE]
}

fn removeVCFFormatAnnotations(vc: VariantContext, fields: &[String]) -> HtsResult<VariantContext> {
    let g = genotype(&vc)?;
    let mut attributes = g.getExtendedAttributes();
    if attributes.is_empty() {
        return Ok(vc);
    }
    for field in fields {
        attributes.remove(field);
    }
    let updated = GenotypeBuilder::fromGenotypeWithAttributes(g, attributes).into_genotype();
    let mut builder = Builder::fromOwnedVariant(vc);
    builder.genotypeList([updated]);
    builder.makeOwned().map_err(error)
}

impl ReblockGVCF<'_> {
    fn apply(&mut self, variant: VariantContext, source: &str) -> HtsResult<()> {
        // MultiVariantWalker.traverse wraps UserExceptions thrown by apply in a
        // GATKException. Writer construction and close are outside that boundary.
        if !variant.hasAllele(&Allele::NON_REF_ALLELE) {
            let cause = exception("org.broadinstitute.hellbender.exceptions.UserException", format!(
                "Variant Context at {}:{} does not contain a <NON-REF> allele. This tool is only intended for use with GVCFs.",
                variant.getContig(), variant.getStart()
            ));
            return Err(MultiVariantWalker::traversalFailure(&variant, source, cause));
        }
        let original = if self.options.formatAnnotationsToRemove.is_empty() {
            variant
        } else {
            removeVCFFormatAnnotations(variant, &self.options.formatAnnotationsToRemove)?
        };
        self.regenotypeVC(original, source)
    }

    fn previousEnd(&self, vc: &VariantContext) -> Option<i32> {
        self.vcfWriter.getVcfOutputEnd()
            .filter(|(contig, _)| *contig == vc.getContig())
            .map(|(_, end)| end)
    }

    fn regenotypeVC(&mut self, original: VariantContext, source: &str) -> HtsResult<()> {
        let options = &self.options;
        if isHomRefBlock(&original) {
            if self.previousEnd(&original).is_some_and(|end| original.getEnd() <= end) {
                return Ok(());
            }
            let g = genotype(&original)?;
            if options.dropLowQuals
                && (!g.hasGQ() || f64::from(g.getGQ()) < options.rgqThreshold || g.getGQ() == 0)
            {
                return Ok(());
            }
            if !g.hasPL() {
                let contig = original.getContig();
                let start = original.getStart();
                // Both missing-PL branches submit once inside the conditional
                // and again below it. The second record is the original call.
                let first = if g.hasGQ() {
                    if warnEnabled() {
                        let sample = g.getSampleName().unwrap_or("null");
                        warning("ReblockGVCF", format_args!(
                            "PL is missing for hom ref genotype at at least one position for sample {sample}: {contig}:{start}.  Using GQ to determine quality."
                        ));
                    }
                    original.clone()
                } else {
                    let message = format!("Homozygous reference genotypes must contain GQ or PL. Both are missing for hom ref genotype at {contig}:{start}");
                    if !options.allowMissingHomRefData {
                        let cause = exception(
                            "org.broadinstitute.hellbender.exceptions.UserException$BadInput",
                            format!("Bad input: {message}"),
                        );
                        return Err(MultiVariantWalker::traversalFailure(&original, source, cause));
                    }
                    if warnEnabled() {
                        warning("ReblockGVCF", format_args!("{message}"));
                    }
                    let mut gb = GenotypeBuilder::fromGenotype(g);
                    gb.GQ(0).PL(vec![0, 0, 0]);
                    let mut builder = Builder::fromVariant(&original);
                    builder.genotypeList([gb.into_genotype()]);
                    builder.makeOwned().map_err(error)?
                };
                self.vcfWriter.add(first, self.reference)?;
            }
            return self.vcfWriter.add(original, self.reference);
        }

        let result = if options.dropLowQuals && original.getAttributeAsInt("DP", 0).map_err(error)? > 0
            && !isMonomorphicCallWithAlts(&original, options)?
        {
            let Some(called) = self.genotypingEngine.calculateGenotypes(&original)? else {
                return Ok(());
            };
            let annotations = subsetAnnotationsIfNecessary(
                &self.annotations, &self.genotypes, options.doQualApprox, options.posteriorsKey.as_deref(),
                &original, &called, &options.annotationsToKeep,
            )?;
            let mut builder = Builder::fromOwnedVariant(called);
            builder.attributes(annotations.as_ref().unwrap_or_else(|| original.getAttributes()));
            builder.makeOwned().map_err(error)?
        } else {
            original
        };

        if shouldBeReblocked(&result, options)? {
            let end = self.previousEnd(&result);
            if end.is_some_and(|pos| result.getEnd() <= pos) {
                return Ok(());
            }
            if let Some(block) = lowQualVariantToGQ0HomRef(&result, options, end, self.reference)? {
                self.vcfWriter.add(block.makeOwned().map_err(error)?, self.reference)?;
            }
        } else if let Some(trimmed) = cleanUpHighQualityVariant(
            &result, options, &self.alleleBasedLengthAnnots, &self.annotations,
            &self.genotypes, &mut self.vcfWriter, self.reference,
        )? {
            self.vcfWriter.add(trimmed, self.reference)?;
        }
        Ok(())
    }
}

fn addRefBlockIfNecessary(
    original: &VariantContext,
    allelesToDrop: &[Allele],
    trimmed: &VariantContext,
    refBlockDepth: i32,
    options: &Options,
    writer: &mut ReblockingGVCFWriter<'_>,
    reference: &mut ReferenceContext,
) -> HtsResult<()> {
    let oldLength = original.getReference().length();
    let newLength = trimmed.getReference().length();
    let g = genotype(original)?;
    // Unlike the low-quality branch this lookup has no contig predicate.
    let last = writer.getVcfOutputEnd().map_or(-1, |(_, end)| end);
    if newLength >= oldLength {
        return Ok(());
    }
    let Some(values) = getGenotypePosteriorsOtherwiseLikelihoods(g, options.posteriorsKey.as_deref())?
    else {
        return Ok(());
    };
    // AlleleLengthComparator uses the base string, not the symbolic display
    // spelling. Non-symbolic base strings are ASCII. Ties retain the first ALT.
    let shortest = allelesToDrop.iter()
        .filter(|a| **a != Allele::SPAN_DEL)
        .min_by_key(|a| if a.isNoCall() { 1 } else { a.getBases().len() })
        .ok_or_else(|| {
            let names = allelesToDrop.iter().map(ToString::to_string).collect::<Vec<_>>();
            exception("org.broadinstitute.hellbender.exceptions.GATKException", format!(
                "No shortest ALT at {} across alleles: [{}]", original.getStart(), names.join(", ")
            ))
        })?;
    let keep = [original.getAlleleIndex(original.getReference()), original.getAlleleIndex(shortest)];
    let mut likelihoods = subsettedPLIndices(g.getPloidy(), original.getNAlleles(), &keep)?;
    // Reuse the private index buffer. The original PL or PP vector is
    // still needed for annotations.
    for value in &mut likelihoods {
        *value = element(&values, *value as usize)?;
    }
    let min = likelihoods.iter().min().copied().unwrap_or(0);
    for value in &mut likelihoods {
        *value = value.wrapping_sub(min);
    }
    if element(&likelihoods, 0)? != 0 {
        // GATK writes element zero in the first iteration. Later iterations
        // must see its new value rather than the old reference likelihood.
        for i in 0..likelihoods.len() {
            likelihoods[i] = likelihoods[i].wrapping_sub(likelihoods[0]).max(0);
        }
    }

    let stop = original.getEnd();
    let start = stop.wrapping_sub(oldLength - newLength).max(last).wrapping_add(1);
    let contig = original.getContig();
    let base = reference.getRefBaseAtPosition(contig, start)?;
    let allele = Allele::createByte(base, true).map_err(error)?;
    let gq = secondSmallestMinusSmallest(&likelihoods);
    let mut gb = GenotypeBuilder::new();
    gb.PL(likelihoods).GQ(gq).alleles([allele.clone(), allele.clone()]).DP(refBlockDepth);
    if start > last && stop > last {
        let mut block = Builder::new();
        block.chr(contig).start(i64::from(start)).stop(i64::from(stop))
            .alleles([allele, Allele::NON_REF_ALLELE])
            .attribute("END", stop)
            .genotypeList([gb.into_genotype()]);
        writer.add(block.makeOwned().map_err(error)?, reference)?;
    }
    Ok(())
}
