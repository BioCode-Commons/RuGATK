//! NuMTFilterTool for local germline or somatic VCF inputs.
#![allow(non_snake_case)]
use crate::{
    allele_filter_utils_native::getMergedASFilterString,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{AS_FILTER_STATUS_KEY, POSSIBLE_NUMT_FILTER_NAME},
    gatk_vcf_header_lines_native::getFilterLine,
    mutect2_allele_filter_native::getDataByAllele,
    queryname_sam::exception,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use commons_math::distribution::PoissonDistribution35;
use ruhtsjdk::htsjdk::variant::variantcontext::{
    writer::VariantContextWriter, VariantContext, VariantContextBuilder,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME: &str = "autosomal-coverage";
const MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME: &str = "max-numt-autosomal-copies";
const LOWER_BOUND_PROB: f64 = 0.01;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME, "", false, false),
    Spec::new(MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME, "", false, false),
];

fn getMaxAltDepthCutoff(maxNuMTAutosomalCopies: f64, medianAutosomalCoverage: f64) -> HtsResult<i32> {
    let mean = medianAutosomalCoverage * maxNuMTAutosomalCopies / 2.0;
    let autosomalCoverage = PoissonDistribution35::new(mean).map_err(|_| exception(
        "org.apache.commons.math3.exception.NotStrictlyPositiveException", "mean (0)"
    ))?;
    autosomalCoverage.inverse_cumulative_probability(1.0 - LOWER_BOUND_PROB).map_err(internal)
}

fn apply(
    variant: &VariantContext,
    maxAltDepthCutoff: i32,
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    let mut builder = VariantContextBuilder::fromVariant(variant);
    let dataByAllele = getDataByAllele(variant, |g| Ok(g.getAD().map(|ad| ad.to_vec())))?;
    // AD includes the reference observation. As in Java, remove its column
    // only after combining the data by allele across all samples.
    let applied = dataByAllele.into_iter().skip(1)
        .map(|v| v.into_iter().max().unwrap_or(0) < maxAltDepthCutoff)
        .collect::<Vec<_>>();
    if !applied.contains(&false) {
        builder.filter(POSSIBLE_NUMT_FILTER_NAME).map_err(internal)?;
    }
    if applied.contains(&true) {
        builder.attribute(
            AS_FILTER_STATUS_KEY,
            getMergedASFilterString(variant, &applied, POSSIBLE_NUMT_FILTER_NAME)?,
        );
    }
    writer.add(builder.makeOwned().map_err(internal)?).map_err(writerError)
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let number = |name: &str, default: f64| -> HtsResult<f64> {
        match args.get(name) {
            None => Ok(default),
            Some(s) => double::parseDouble(&JStr::from(s)).map_err(|_| Failure(1, format!(
                "Argument {name} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
            ))),
        }
    };
    let medianAutosomalCoverage = number(MEDIAN_AUTOSOMAL_COVERAGE_LONG_NAME, 0.0)?;
    let maxNuMTAutosomalCopies = number(MAX_NUMT_COPIES_IN_AUTOSOME_LONG_NAME, 4.0)?;
    let mut walker = VariantWalkerBase::new(args, &mut Vec::new())?;
    let mut header = walker.getHeaderForVariants().clone();
    header.addMetaDataLine(getFilterLine(POSSIBLE_NUMT_FILTER_NAME)?);
    let mut writer = walker.createVCFWriter(args)?;
    let status = writer.writeHeader(&header).map_err(writerError).and_then(|()| {
        let maxAltDepthCutoff = if maxNuMTAutosomalCopies > 0.0 && medianAutosomalCoverage > 0.0 {
            getMaxAltDepthCutoff(maxNuMTAutosomalCopies, medianAutosomalCoverage)?
        } else { 0 };
        walker.traverse(|vc| apply(&vc, maxAltDepthCutoff, &mut *writer))
    });
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
