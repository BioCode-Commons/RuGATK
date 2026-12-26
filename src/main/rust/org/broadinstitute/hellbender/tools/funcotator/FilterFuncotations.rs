//! Two-pass filtering of VCF annotations produced by Funcotator.
#![allow(non_snake_case)]
#[path = "filtrationRules/AutosomalRecessiveConstants.rs"]
mod ar;
#[path = "filtrationRules/ClinVarFilter.rs"]
mod clinvar;
#[path = "FilterFuncotationsConstants.rs"]
mod constants;
#[path = "filtrationRules/AlleleFrequencyExacUtils.rs"]
mod exac;
#[path = "filtrationRules/FuncotationFilter.rs"]
mod filter;
#[path = "filtrationRules/AlleleFrequencyUtils.rs"]
mod freq;
#[path = "FuncotationMap.rs"]
mod funcotation_map;
#[path = "FuncotatorUtils.rs"]
pub(crate) mod funcotator_utils;
#[path = "filtrationRules/AlleleFrequencyGnomadUtils.rs"]
mod gnomad;
#[path = "filtrationRules/ArHetvarFilter.rs"]
mod het;
#[path = "filtrationRules/ArHomvarFilter.rs"]
mod hom;
#[path = "filtrationRules/LmmFilter.rs"]
mod lmm;
#[path = "filtrationRules/LofFilter.rs"]
mod lof;
#[path = "filtrationRules/FuncotationFiltrationRule.rs"]
mod rule;
#[path = "filtrationRules/TwoPassFuncotationFilter.rs"]
mod two_pass;
#[path = "FilterFuncotationsUtils.rs"]
mod utils;

use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use constants::*;
use filter::FuncotationFilter;
use funcotation_map::Transcript;
use funcotator_utils::{
    createAlleleToFuncotationMapFromFuncotationVcfAttribute,
    extractFuncotatorKeysFromHeaderDescription, FUNCOTATOR_VCF_FIELD_NAME,
};
use het::ArHetvarFilter;
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        VariantAttribute as Value, VariantContext as VC, VariantContextBuilder as Builder,
    },
    vcf::{VCFFilterHeaderLine, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsStr, process::ExitCode};
use two_pass::TwoPassFuncotationFilter;

const REF_VERSION: &str = "ref-version";
const AF_SOURCE: &str = "allele-frequency-data-source";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(REF_VERSION, REF_VERSION, false, false).required(),
    Spec::new(AF_SOURCE, AF_SOURCE, false, false).required(),
];

#[derive(Copy, Clone)]
enum AlleleFrequencyDataSource {
    Exac,
    Gnomad,
}

#[track_caller]
fn gatk(message: &str) -> Failure {
    exception(
        "org.broadinstitute.hellbender.exceptions.GATKException",
        message,
    )
}

fn getMatchingFilters(
    v: &VC,
    het: &ArHetvarFilter<'_>,
    source: AlleleFrequencyDataSource,
    classification: &str,
) -> HtsResult<Vec<&'static str>> {
    let mut names = Vec::new();
    let filters: [&dyn FuncotationFilter; 5] = [
        &clinvar::ClinVarFilter,
        &lof::LofFilter,
        &lmm::LmmFilter,
        &hom::ArHomvarFilter,
        het,
    ];
    let maps =
        createAlleleToFuncotationMapFromFuncotationVcfAttribute(het.keys, v, &het.transcript)?;
    for map in &maps {
        for entries in utils::getTranscriptFuncotations(map) {
            let fields = rule::Context {
                entries,
                variant: v,
                maf: freq::frequency(entries, source)?,
                classification,
                gene: &het.gene,
            };
            for f in filters {
                if f.checkFilter(&fields)? && !names.contains(&f.getFilterName()) {
                    names.push(f.getFilterName());
                }
            }
        }
    }
    // The four distinct ASCII rule names fit a Java HashSet at its first
    // capacity. Preserve Java's iteration order when more than one rule matches.
    names.sort_by_key(|name| {
        let hash = name
            .bytes()
            .fold(0u32, |h, b| h.wrapping_mul(31).wrapping_add(u32::from(b)));
        (hash ^ (hash >> 16)) & 15
    });
    Ok(names)
}

fn applyFilters(vc: VC, matches: Vec<&str>) -> HtsResult<VC> {
    let mut builder = Builder::fromOwnedVariant(vc);
    if matches.is_empty() {
        builder
            .attribute(CLINSIG_INFO_KEY, CLINSIG_INFO_NOT_SIGNIFICANT)
            .filter(NOT_CLINSIG_FILTER)
            .map_err(internal)?;
    } else {
        builder
            .attribute(CLINSIG_INFO_KEY, matches.join(FILTER_DELIMITER))
            .passFilters();
    }
    builder.makeOwned().map_err(internal)
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let choice = |name: &str, ty: &str, choices: &[&str]| {
        let raw = args.get(name).unwrap_or_default();
        choices.iter().position(|&c|c==raw).ok_or_else(||Failure(1,format!("Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {ty}. Allowed values are Possible values: {{{}}} ",choices.join(", "))))
    };
    let version = if choice(REF_VERSION, "Reference", &["b37", "hg19", "hg38"])? == 2 {
        27
    } else {
        19
    };
    let source = if choice(AF_SOURCE, "AlleleFrequencyDataSource", &["exac", "gnomad"])? == 0 {
        AlleleFrequencyDataSource::Exac
    } else {
        AlleleFrequencyDataSource::Gnomad
    };
    let mut input = VariantWalkerBase::new(args, &mut Vec::new())?;
    let mut header = input.getHeaderForVariants().clone();
    let description=header.getInfoHeaderLine(FUNCOTATOR_VCF_FIELD_NAME).ok_or_else(||user("Bad input: Could not extract Funcotation keys from FUNCOTATION field in input VCF header."))?.getDescription().to_owned();
    let keys = extractFuncotatorKeysFromHeaderDescription(&description)?;
    let mut writer = input.createVCFWriter(args)?;
    let status = (|| {
        header.addMetaDataLine(
            VCFFilterHeaderLine::new(NOT_CLINSIG_FILTER, NOT_CLINSIG_FILTER_DESCRIPTION)
                .map_err(internal)?,
        );
        header.addMetaDataLine(
            VCFInfoHeaderLine::new(
                CLINSIG_INFO_KEY,
                1,
                VCFHeaderLineType::String,
                CLINSIG_INFO_KEY_DESCRIPTION,
            )
            .map_err(internal)?,
        );
        writer.writeHeader(&header).map_err(internal)?;
        let mut het = ArHetvarFilter::new(&keys, version);
        input.traverse(|v| het.firstPassApply(&v))?;
        het.afterFirstPass()?;
        let classification = format!("Gencode_{version}_variantClassification");
        input.traverse(|v| {
            let matches = getMatchingFilters(&v, &het, source, &classification)?;
            writer.add(applyFilters(v, matches)?).map_err(writerError)
        })
    })();
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    input.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
