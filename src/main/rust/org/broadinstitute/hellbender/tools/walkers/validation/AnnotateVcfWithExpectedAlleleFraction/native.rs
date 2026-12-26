//! AnnotateVcfWithExpectedAlleleFraction for local VCF inputs.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    mixing_fraction_native::MixingFraction,
    queryname_sam::exception,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, Genotype, VariantAttribute, VariantContext, VariantContextBuilder,
    },
    vcf::{VCFHeader, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{collections::HashMap, ffi::OsStr, path::Path, process::ExitCode};

const MIXING_FRACTIONS_TABLE_NAME: &str = "mixing-fractions";
const EXPECTED_ALLELE_FRACTION_NAME: &str = "AF_EXP";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(MIXING_FRACTIONS_TABLE_NAME, MIXING_FRACTIONS_TABLE_NAME, false, false).required(),
];

fn onTraversalStart(
    input: &VCFHeader,
    table: &Path,
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<Vec<f64>> {
    let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
    lines.push(VCFInfoHeaderLine::new(
        EXPECTED_ALLELE_FRACTION_NAME, 1, VCFHeaderLineType::Float,
        "expected allele fraction in pooled bam",
    ).map_err(internal)?.into());
    // Java constructs the header before adding the default tool lines to
    // the original Set. Those later additions are not in the VCF header.
    let header = VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
        .map_err(internal)?;
    writer.writeHeader(&header).map_err(writerError)?;

    let fractions = MixingFraction::readMixingFractions(table)?;
    let mut bySample = HashMap::with_capacity(fractions.len());
    for row in &fractions {
        let name = row.getSample();
        let fraction = row.getMixingFraction();
        if let Some(old) = bySample.insert(name, fraction) {
            return Err(exception("java.lang.IllegalStateException", format!(
                "Duplicate key {name} (attempted merging values {} and {})",
                double::toString(old), double::toString(fraction)
            )));
        }
    }
    input.getSampleNamesInOrder().unwrap_or_default().iter().map(|sample| {
        bySample.get(sample.as_str()).copied().ok_or_else(|| Failure(
            3, format!("java.lang.NullPointerException\nRust source: {}:{}", file!(), line!())
        ))
    }).collect()
}

fn weight(g: &Genotype) -> f64 {
    if g.isHomVar() { 1.0 } else if g.isHet() { 0.5 } else { 0.0 }
}

fn apply(
    vc: VariantContext,
    fractions: &[f64],
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    let genotypes = vc.getGenotypes().iterator().map_err(internal)?;
    if genotypes.len() != fractions.len() {
        return Err(exception("org.apache.commons.math3.exception.DimensionMismatchException",
            format!("{} != {}", genotypes.len(), fractions.len())));
    }
    // MathArrays.ebeMultiply followed by MathUtils.sum. Keep the original
    // sample encounter order and left-to-right additions, including zero
    // products (which matter for non-finite fractions).
    let mut expectedAlleleFraction = 0.0;
    for (genotype, fraction) in genotypes.zip(fractions) {
        let product = weight(genotype) * fraction;
        expectedAlleleFraction += product;
    }
    let mut builder = VariantContextBuilder::fromVariant(&vc);
    builder.attribute(EXPECTED_ALLELE_FRACTION_NAME, VariantAttribute::Double(expectedAlleleFraction));
    writer.add(builder.makeOwned().map_err(internal)?).map_err(writerError)
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let mut walker = VariantWalkerBase::new(args, &mut Vec::new())?;
    let mut writer = walker.createVCFWriter(args)?;
    let table = Path::new(args.get(MIXING_FRACTIONS_TABLE_NAME).unwrap());
    let status = onTraversalStart(walker.getHeaderForVariants(), table, &mut *writer)
        .and_then(|fractions| walker.traverse(|vc| apply(vc, &fractions, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
