//! Average scalar INFO fields over heterozygous and homozygous alternative calls.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_vcf_constants::RAW_GENOTYPE_COUNT_KEY,
    queryname_sam::exception,
    variant_walker::native::user,
    variant_walker_base_native::{internal, run_cli, writerError, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        writer::VariantContextWriter, VariantAttribute, VariantAttributes, VariantContext,
        VariantContextBuilder,
    },
    vcf::{VCFHeader, VCFHeaderLineType, VCFInfoHeaderLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{double::parseDouble, j_str::JStr};
use std::{ffi::OsStr, process::ExitCode};

const ANNOTATION_LIST_LONG_NAME: &str = "summed-annotation-to-divide";
const ANNOTATION_LIST_SHORT_NAME: &str = "summed-annotation";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required().taggable(),
    Spec::new(ANNOTATION_LIST_LONG_NAME, ANNOTATION_LIST_SHORT_NAME, false, true).required(),
];

fn onTraversalStart(
    header: &mut VCFHeader,
    annotations: &[(&str, String)],
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    if annotations.is_empty() {
        return Err(user(format!("--{ANNOTATION_LIST_LONG_NAME} must be provided.")));
    }
    for (name, average) in annotations {
        let description = format!(
            "Average of {name} annotation across samples. See {name} header line for more information."
        );
        let line = VCFInfoHeaderLine::new(average, 1, VCFHeaderLineType::Float, &description)
            .map_err(|e| exception(e.className(), e.getMessage()))?;
        header.addMetaDataLine(line);
    }
    writer.writeHeader(header).map_err(writerError)
}

fn apply(
    variant: VariantContext,
    annotations: &[(&str, String)],
    writer: &mut dyn VariantContextWriter,
) -> HtsResult<()> {
    let info = variant.getCommonInfo();
    if !info.hasAttribute(RAW_GENOTYPE_COUNT_KEY) {
        return Err(user(format!(
            "Need annotation {RAW_GENOTYPE_COUNT_KEY} at site {}:{}",
            variant.getContig(), variant.getStart()
        )));
    }
    let genotypeCounts = info.getAttributeAsStringList(RAW_GENOTYPE_COUNT_KEY, "");
    let count = |i: usize| {
        let s = genotypeCounts.get(i).ok_or_else(|| exception(
            "java.lang.IndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", genotypeCounts.len()),
        ))?.as_deref().unwrap_or_default();
        parseDouble(&JStr::from(s)).map_err(|_| exception(
            "java.lang.NumberFormatException",
            if s.is_empty() { "empty String".to_owned() } else { format!("For input string: \"{s}\"") },
        ))
    };
    let counter = count(1)? + count(2)?;
    if counter > 0.0 {
        let mut finalAnnotations = VariantAttributes::new();
        for (name, average) in annotations {
            if info.hasAttribute(name) {
                let value = info.getAttributeAsDouble(name, 0.0)
                    .map_err(|e| exception(e.className(), e.getMessage()))?;
                finalAnnotations.insert(average.clone(), VariantAttribute::Double(value / counter));
            }
        }
        let mut builder = VariantContextBuilder::fromVariant(&variant);
        builder.putAttributes(&finalAnnotations);
        writer.add(builder.makeOwned().map_err(internal)?).map_err(writerError)
    } else {
        writer.add(variant).map_err(writerError)
    }
}

fn execute(args: &ParsedArguments<'_>) -> HtsResult<()> {
    let annotations: Vec<_> = args.values(ANNOTATION_LIST_LONG_NAME).iter()
        .map(|key| (key.as_str(), format!("AVERAGE_{key}"))).collect();
    let mut walker = VariantWalkerBase::new(args, &mut Vec::new())?;
    let mut header = walker.getHeaderForVariants().clone();
    let mut writer = walker.createVCFWriter(args)?;
    let status = onTraversalStart(&mut header, &annotations, &mut *writer)
        .and_then(|()| walker.traverse(|vc| apply(vc, &annotations, &mut *writer)));
    let closed = writer.close().map_err(internal);
    status?;
    closed?;
    walker.close()
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    run_cli(args, OPTIONS, execute)
}
