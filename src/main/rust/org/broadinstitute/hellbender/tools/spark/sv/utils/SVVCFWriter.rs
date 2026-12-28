//! Local-file implementation of the Spark SV writer.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::createFile,
    gatksv_vcf_constants as C,
    gatksv_vcf_header_lines as lines,
    sv_type::getKnownTypes,
};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::{
            writer::{VariantContextWriter, VariantContextWriterBuilder},
            VariantAttribute, VariantContext,
        },
        vcf::{VCFConstants, VCFHeader, VCFMetadataLine, VCFStandardHeaderLines},
    },
};
use rupicard_jdk::java::util::hash_map::HashMap;
use std::io::{BufWriter, Write};

pub fn writeVCF(
    localVariants: Vec<VariantContext>,
    vcfFileName: &str,
    referenceSequenceDictionary: &SAMSequenceDictionary,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
    logger: Option<&mut dyn FnMut(&str)>,
) -> HtsResult<()> {
    writeVCFWithOptionalName(
        localVariants, Some(vcfFileName), referenceSequenceDictionary, defaultToolVCFHeaderLines, logger,
    )
}

/// An explicitly cleared String argument is not a path named "null".
/// In SVVCFWriter the path is first consumed by BucketUtils.createFile,
/// after sorting the variants and reporting the per-type counts.
pub(crate) fn writeVCFWithOptionalName(
    localVariants: Vec<VariantContext>,
    vcfFileName: Option<&str>,
    referenceSequenceDictionary: &SAMSequenceDictionary,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
    logger: Option<&mut dyn FnMut(&str)>,
) -> HtsResult<()> {
    let sorted = sortVariantsByCoordinate(localVariants, referenceSequenceDictionary)?;
    if let Some(logger) = logger {
        logNumOfVarByTypes(&sorted, logger)?;
    }
    let name = vcfFileName.ok_or_else(|| Failure(
        3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
    ))?;
    writeVariants(name, sorted, referenceSequenceDictionary, defaultToolVCFHeaderLines)
}

fn logNumOfVarByTypes(variants: &[VariantContext], logger: &mut dyn FnMut(&str)) -> HtsResult<()> {
    logger(&format!("Discovered a total of {} records: ", variants.len()));
    let mut counts = HashMap::<&str, i64>::new();
    let unsupported = |_| Failure(69, "SV type grouping requires Java tree bin ordering".into());
    for variant in variants {
        let key = match variant.getAttribute(C::SVTYPE) {
            Some(VariantAttribute::String(s)) => s.as_str(),
            None | Some(VariantAttribute::Null) => return Err(Failure(3,
                "java.lang.NullPointerException: element cannot be mapped to a null key".into())),
            _ => return Err(Failure(3, "java.lang.ClassCastException: SVTYPE must be a String".into())),
        };
        *counts.computeIfAbsent(key, |_| Some(0)).map_err(unsupported)?
            .expect("non-null grouping accumulator") += 1;
    }
    let mut absent = getKnownTypes();
    for (&key, value) in counts.entrySet().map_err(unsupported)? {
        logger(&format!("  {key}: {value}"));
        absent.remove(key);
    }
    logger(&format!("  And none of : [{}]", absent.into_iter().collect::<Vec<_>>().join(", ")));
    Ok(())
}

pub fn sortVariantsByCoordinate(
    mut variants: Vec<VariantContext>,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<VariantContext>> {
    // Stream.sorted does not invoke its comparator for zero or one record.
    if variants.len() < 2 {
        return Ok(variants);
    }
    if variants.iter().any(|v| dictionary.getSequenceIndex(v.getContig()) < 0) {
        return Err(Failure(3, "java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
    }
    // IntervalUtils.compareLocatables followed by the two String.compareTo
    // tie breakers. Stable sorting preserves encounter order on exact ties.
    variants.sort_by(|a, b| {
        dictionary.getSequenceIndex(a.getContig()).cmp(&dictionary.getSequenceIndex(b.getContig()))
            .then_with(|| a.getStart().cmp(&b.getStart()))
            .then_with(|| a.getEnd().cmp(&b.getEnd()))
            .then_with(|| {
                let s1 = a.getAttributeAsString(C::INSERTED_SEQUENCE, "").unwrap_or_default();
                let s2 = b.getAttributeAsString(C::INSERTED_SEQUENCE, "").unwrap_or_default();
                s1.encode_utf16().cmp(s2.encode_utf16())
            })
            .then_with(|| a.getID().encode_utf16().cmp(b.getID().encode_utf16()))
    });
    Ok(variants)
}

fn failure(error: impl std::fmt::Display) -> Failure {
    Failure(3, error.to_string())
}

fn writeVariants(
    fileName: &str,
    variants: Vec<VariantContext>,
    dictionary: &SAMSequenceDictionary,
    defaultToolVCFHeaderLines: impl IntoIterator<Item = VCFMetadataLine>,
) -> HtsResult<()> {
    // The upstream builder receives a stream, not a file name. The suffix
    // therefore selects neither a compressor nor an index.
    let file = createFile(fileName).map_err(|mut error| {
        error.1.insert_str(0, "org.broadinstitute.hellbender.exceptions.UserException$CouldNotCreateOutputFile: ");
        error
    })?;
    let mut writer = getVariantContextWriter(BufWriter::new(file), dictionary)?;
    let mut header = getVcfHeader(dictionary)?;
    for line in defaultToolVCFHeaderLines {
        header.addMetaDataLine(line);
    }
    writer.writeHeader(&header).map_err(failure)?;
    for variant in variants {
        writer.add(variant).map_err(failure)?;
    }
    writer.close().map_err(failure)
}

pub fn getVcfHeader(referenceSequenceDictionary: &SAMSequenceDictionary) -> HtsResult<VCFHeader> {
    let mut lines = Vec::new();
    lines.extend(lines::getSymbAltAlleleLines().iter().cloned().map(VCFMetadataLine::Simple));
    lines.extend(lines::getInfoLines().iter().cloned().map(VCFMetadataLine::Info));
    lines.push(VCFMetadataLine::Info(
        VCFStandardHeaderLines::getInfoLine(VCFConstants::END_KEY).map_err(failure)?.clone(),
    ));
    lines.extend(lines::getFormatLines().iter().cloned().map(VCFMetadataLine::Format));
    lines.extend(lines::getFilterLines().iter().cloned().map(VCFMetadataLine::Filter));
    let mut header = VCFHeader::fromMetaData(lines);
    header.setSequenceDictionary(referenceSequenceDictionary).map_err(failure)?;
    Ok(header)
}

fn getVariantContextWriter(
    outputStream: impl Write + Send + 'static,
    referenceSequenceDictionary: &SAMSequenceDictionary,
) -> HtsResult<Box<dyn VariantContextWriter>> {
    VariantContextWriterBuilder::new()
        .clearOptions()
        .setOutputStream(outputStream)
        .setReferenceDictionary(referenceSequenceDictionary.clone())
        .build()
        .map_err(failure)
}
