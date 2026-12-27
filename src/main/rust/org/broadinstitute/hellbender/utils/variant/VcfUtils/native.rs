//! Native VcfUtils methods for VCF headers and indexing.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    gatk_variant_context_utils_native::{mergedSampleName, GenotypeMergeType},
    gatk_vcf_constants::{ASSEMBLY_NAME_KEY, CONTIG_ID_KEY, CONTIG_LENGTH_KEY},
    gatk_vcf_index_type::GATKVCFIndexType,
    variant_walker::native::user,
    variant_walker_base_native::internal,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMSequenceDictionary, SAMSequenceRecord},
    variant::vcf::{
        VCFContigHeaderLine, VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFMetadataLine,
    },
};
use std::borrow::Cow;

pub const VCF_FILE_EXTENSION: &str = "vcf";
pub const BCF_FILE_EXTENSION: &str = "bcf";
pub const DEFAULT_GVCF_INDEX_TYPE: GATKVCFIndexType = GATKVCFIndexType::LINEAR;
pub const DEFAULT_GVCF_INDEX_PARAMETER: i32 = 128000;

pub fn usingGVCFIndexingArguments(
    variantIndexType: Option<GATKVCFIndexType>,
    variantIndexParameter: i32,
) -> bool {
    variantIndexType == Some(DEFAULT_GVCF_INDEX_TYPE)
        && variantIndexParameter == DEFAULT_GVCF_INDEX_PARAMETER
}

/// VCFHeader checks uniqueness and stores Java's sorted order when it reads
/// the sample columns. A metadata-only header has no columns or sorted cache.
pub fn getSortedSampleSetForHeader(header: &VCFHeader) -> &[String] {
    header
        .getSampleNamesInOrder()
        .unwrap_or_else(|| header.getGenotypeSamples())
}

/// The input iterator supplies the entries of the source-name to header map.
pub fn getSortedSampleSet<'a>(
    headers: impl IntoIterator<Item = (&'a str, &'a VCFHeader)>,
    mergeOption: Option<GenotypeMergeType>,
) -> Cow<'a, [String]> {
    let mut entries = headers.into_iter().peekable();
    let Some(first) = entries.next() else {
        return Cow::Borrowed(&[]);
    };
    let uniquify = mergeOption == Some(GenotypeMergeType::UNIQUIFY);
    if !uniquify && entries.peek().is_none() {
        return Cow::Borrowed(getSortedSampleSetForHeader(first.1));
    }
    let mut samples = Vec::new();
    for (name, header) in std::iter::once(first).chain(entries) {
        samples.extend(
            header
                .getGenotypeSamples()
                .iter()
                .map(|sample| mergedSampleName(name, sample, uniquify)),
        );
    }
    samples.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
    samples.dedup();
    Cow::Owned(samples)
}

pub fn updateHeaderContigLines<'a>(
    mut lines: Vec<VCFMetadataLine>,
    reference: impl Into<Option<&'a HtsPath>>,
    dictionary: &SAMSequenceDictionary,
    referenceNameOnly: bool,
) -> HtsResult<Vec<VCFMetadataLine>> {
    lines
        .retain(|line| !matches!(line, VCFMetadataLine::Contig(_)) && line.getKey() != "reference");
    let reference = reference.into();
    let file = reference
        .map(|path| {
            path.toPath()
                .map_err(user)?
                .file_name()
                .and_then(|s| s.to_str())
                .ok_or_else(|| internal("Missing reference file name"))
        })
        .transpose()?;
    makeContigHeaderLines(&mut lines, dictionary, file)?;
    if let (Some(path), Some(name)) = (reference, file) {
        let value = if referenceNameOnly {
            name.rsplit_once('.').map_or(name, |(stem, _)| stem)
        } else {
            path.getURI()
        };
        lines.push(
            VCFHeaderLine::new("reference", value)
                .map_err(internal)?
                .into(),
        );
    }
    Ok(lines)
}

fn makeContigHeaderLines(
    lines: &mut Vec<VCFMetadataLine>,
    dictionary: &SAMSequenceDictionary,
    assembly: Option<&str>,
) -> HtsResult<()> {
    lines.reserve(dictionary.getSequences().len() + usize::from(assembly.is_some()));
    for record in dictionary.getSequences() {
        lines.push(makeContigHeaderLine(record, assembly)?.into());
    }
    Ok(())
}

fn makeContigHeaderLine(
    record: &SAMSequenceRecord,
    assembly: Option<&str>,
) -> HtsResult<VCFContigHeaderLine> {
    let mut fields = VCFHeaderFields::new();
    fields.insert(
        CONTIG_ID_KEY,
        record
            .getSequenceName()
            .ok_or_else(|| internal("Unnamed contig"))?,
    );
    fields.insert(CONTIG_LENGTH_KEY, record.getSequenceLength().to_string());
    if let Some(assembly) = assembly {
        fields.insert(ASSEMBLY_NAME_KEY, assembly);
    }
    VCFContigHeaderLine::fromFields(fields, record.getSequenceIndex()).map_err(internal)
}
