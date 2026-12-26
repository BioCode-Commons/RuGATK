//! MTLowHeteroplasmyFilterTool with two complete VCF passes.
#![allow(non_snake_case)]
use crate::{
    allele_filter_utils_native::getMergedASFilterString,
    failure::{Failure, HtsResult},
    gatk_vcf_constants::{ALLELE_FRACTION_KEY, AS_FILTER_STATUS_KEY, LOW_HET_FILTER_NAME},
    gatk_vcf_header_lines_native::getFilterLine,
    mutect2_allele_filter_native::getAltDataByAllele,
    queryname_sam::exception,
    variant_context_getters_native::getAttributeAsDoubleArray,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::variantcontext::{
    writer::VariantContextWriter, Genotype, VariantContext, VariantContextBuilder,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const MAX_ALLOWED_LOW_HETS_LONG_NAME: &str = "max-allowed-low-hets";
const LOW_HET_THRESHOLD_LONG_NAME: &str = "low-het-threshold";
// In 4.7.0.0 this is a final primitive. Both Java predicates use a literal
// 0.1 even when Barclay has successfully parsed a different value.
const LOW_HET_THRESHOLD: f64 = 0.1;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(MAX_ALLOWED_LOW_HETS_LONG_NAME, "", false, false),
    Spec::new(LOW_HET_THRESHOLD_LONG_NAME, "", false, false),
];

fn getData(g: &Genotype) -> HtsResult<Vec<f64>> {
    getAttributeAsDoubleArray(g, ALLELE_FRACTION_KEY, f64::MAX)?.ok_or_else(||
        exception("java.lang.NullPointerException", "Cannot read the array length because \"array\" is null"))
}

fn isSiteLowHeteroplasmy(vc: &VariantContext) -> HtsResult<bool> {
    let mut found = false;
    // Java collects the entire stream. A missing AF in a later genotype
    // must still fail even if an earlier observation was below threshold.
    for genotype in vc.getGenotypes().iterator().map_err(internal)? {
        found |= getData(genotype)?.into_iter().any(|af| af < LOW_HET_THRESHOLD);
    }
    Ok(found)
}

fn areAllelesArtifacts(vc: &VariantContext) -> HtsResult<Vec<bool>> {
    let byAllele = getAltDataByAllele(vc, |g| {
        g.hasExtendedAttribute(ALLELE_FRACTION_KEY).then(|| getData(g)).transpose()
    })?;
    Ok(byAllele.into_iter().map(|values| {
        let max = values.into_iter().reduce(|a, b| {
            if b.is_nan() || (!a.is_nan() && a.total_cmp(&b).is_lt()) { b } else { a }
        });
        max.unwrap_or(0.0) < LOW_HET_THRESHOLD
    }).collect())
}

fn firstPassApply(vc: &VariantContext, count: &mut i32) -> HtsResult<()> {
    if vc.isNotFiltered() && isSiteLowHeteroplasmy(vc)? {
        *count = count.wrapping_add(1);
    }
    Ok(())
}

fn secondPassApply(
    vc: &VariantContext, failedLowHet: bool, writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    let mut builder = VariantContextBuilder::fromVariant(vc);
    if failedLowHet {
        let applied = areAllelesArtifacts(vc)?;
        if !applied.contains(&false) {
            builder.filter(LOW_HET_FILTER_NAME).map_err(internal)?;
        }
        if applied.contains(&true) {
            builder.attribute(AS_FILTER_STATUS_KEY, getMergedASFilterString(vc, &applied, LOW_HET_FILTER_NAME)?);
        }
    }
    writer.add(builder.makeOwned().map_err(internal)?).map_err(writerError)
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let maxAllowedLowHets = match args.get(MAX_ALLOWED_LOW_HETS_LONG_NAME) {
        None => 3,
        Some(s) => parseInt(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {MAX_ALLOWED_LOW_HETS_LONG_NAME} has a bad value: {s}. Failure constructing 'Integer' from the string '{s}'."
        )))?,
    };
    if let Some(s) = args.get(LOW_HET_THRESHOLD_LONG_NAME) {
        double::parseDouble(&JStr::from(s)).map_err(|_| Failure(1, format!(
            "Argument {LOW_HET_THRESHOLD_LONG_NAME} has a bad value: {s}. Failure constructing 'Double' from the string '{s}'."
        )))?;
    }
    let mut walker = VariantWalkerBase::new(args, &mut Vec::new())?;
    let mut header = walker.getHeaderForVariants().clone();
    header.addMetaDataLine(getFilterLine(LOW_HET_FILTER_NAME)?);
    let mut writer = walker.createVCFWriter(args)?;
    let status = writer.writeHeader(&header).map_err(writerError).and_then(|()| {
        let mut unfilteredLowHetSites = 0;
        walker.traverse(|vc| firstPassApply(&vc, &mut unfilteredLowHetSites))?;
        let failedLowHet = unfilteredLowHetSites > maxAllowedLowHets;
        walker.traverse(|vc| secondPassApply(&vc, failedLowHet, &mut *writer))
    });
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
