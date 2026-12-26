//! GATK 4.7.0.0 AnnotateVcfWithBamDepth.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::{appendWalkerArguments, getDateTimeForDisplay},
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    read_walker_native::wellformedReadFilter,
    reads_context::{ReadsContext, ReadsDataSource},
    reference_context_native::ReferenceContext,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::{arguments, intervals, report, set_once, user},
};
use ruhtsjdk::htsjdk::{
    samtools::{util::RuntimeIOException, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext, VariantContextBuilder,
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFHeaderLineType,
            VCFInfoHeaderLine, VCFReader, VCFSimpleHeaderLine,
        },
    },
};
use std::{collections::BTreeMap, ffi::OsStr, path::Path, process::ExitCode};

const POOLED_BAM_DEPTH_ANNOTATION_NAME: &str = "BAM_DEPTH";
const TOOL: &str = "AnnotateVcfWithBamDepth";

#[track_caller]
fn internal(e: impl std::fmt::Display) -> Failure {
    Failure(
        3,
        format!("{e}\nRust source: {}", std::panic::Location::caller()),
    )
}

struct AnnotateVcfWithBamDepth {
    vcfWriter: Box<dyn VariantContextWriter>,
}

impl AnnotateVcfWithBamDepth {
    fn onTraversalStart(
        input: &VCFHeader,
        output: &str,
        dictionary: Option<SAMSequenceDictionary>,
        command: &str,
        parameters: &BTreeMap<&str, String>,
    ) -> HtsResult<Self> {
        let enabled =
            |key: &str, default: bool| parameters.get(key).map_or(default, |v| v == "true");
        let mut lines = input.getMetaDataInSortedOrder().map_err(internal)?;
        lines.push(
            VCFInfoHeaderLine::new(
                POOLED_BAM_DEPTH_ANNOTATION_NAME,
                1,
                VCFHeaderLineType::Integer,
                "pooled bam depth",
            )
            .map_err(internal)?
            .into(),
        );
        if enabled("add-output-vcf-command-line", true) {
            let mut fields = VCFHeaderFields::new();
            fields.insert("ID", TOOL);
            fields.insert("CommandLine", command);
            fields.insert("Version", "4.7.0.0");
            fields.insert("Date", getDateTimeForDisplay()?);
            lines.push(VCFHeaderLine::new("source", TOOL).map_err(internal)?.into());
            lines.push(
                VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields)
                    .map_err(internal)?
                    .into(),
            );
        }
        let header = VCFHeader::fromMetaDataAndSamples(lines, input.getGenotypeSamples().to_vec())
            .map_err(internal)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .clearOptions()
            .setOutputPath(output)
            .map_err(internal)?;
        if VariantContextWriterBuilder::determineOutputTypeFromFile(output).map_err(internal)?
            == OutputType::UNSPECIFIED
        {
            builder
                .setOutputFileType(OutputType::VCF)
                .map_err(internal)?;
        }
        if enabled("create-output-variant-index", true) {
            builder
                .setReferenceDictionary(dictionary)
                .setOption(Options::INDEX_ON_THE_FLY);
        }
        if enabled("sites-only-vcf-output", false) {
            builder.setOption(Options::DO_NOT_WRITE_GENOTYPES);
        }
        if enabled("lenient", false) {
            builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER);
        }
        builder.setCreateMD5(enabled("create-output-variant-md5", false));
        let mut vcfWriter = builder.build().map_err(|e| {
            if e.get_ref().is_some_and(|c| c.is::<RuntimeIOException>()) {
                internal(format!("htsjdk.samtools.util.RuntimeIOException: {e}"))
            } else {
                internal(e)
            }
        })?;
        vcfWriter.writeHeader(&header).map_err(internal)?;
        Ok(Self { vcfWriter })
    }

    fn apply(&mut self, vc: &VariantContext, depth: i32) -> HtsResult<()> {
        let annotated = VariantContextBuilder::fromVariant(vc)
            .attribute(POOLED_BAM_DEPTH_ANNOTATION_NAME, depth)
            .make()
            .map_err(internal)?;
        self.vcfWriter.add(annotated).map_err(internal)
    }

    fn depths(
        variants: &[VariantContext],
        readsContext: &mut ReadsContext<'_>,
    ) -> HtsResult<Vec<i32>> {
        let mut depths = vec![0i32; variants.len()];
        if !readsContext.hasBackingDataSource() {
            return Ok(depths);
        }
        let loci = variants
            .iter()
            .map(|vc| {
                SimpleInterval::new(Some(vc.getContig()), vc.getStart(), vc.getEnd()).map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        let intervals = loci.iter().collect::<Vec<_>>();
        for read in readsContext.iteratorForIntervals(&intervals)? {
            let read = read?;
            if read.getReadFailsVendorQualityCheckFlag()
                || read.getDuplicateReadFlag()
                || read.getReadUnmappedFlag()
            {
                continue;
            }
            let start = read.getAlignmentStart();
            let end = read.getAlignmentEnd().map_err(internal)?;
            if end <= start || read.getReferenceName() != variants[0].getContig() {
                continue;
            }
            // All starts are sorted within one contig. A read may completely
            // contain many sites or just part of a long deletion.
            let first = variants.partition_point(|v| v.getStart() < start);
            for (v, depth) in variants[first..].iter().zip(&mut depths[first..]) {
                if v.getStart() > end {
                    break;
                }
                if v.getEnd() <= end {
                    *depth = depth.wrapping_add(1);
                }
            }
        }
        Ok(depths)
    }

    fn applyBatch(
        &mut self,
        variants: &mut Vec<VariantContext>,
        readsContext: &mut ReadsContext<'_>,
    ) -> HtsResult<()> {
        if variants.is_empty() {
            return Ok(());
        }
        match Self::depths(variants, readsContext) {
            Ok(depths) => {
                for (vc, depth) in variants.drain(..).zip(depths) {
                    self.apply(&vc, depth)?;
                }
            }
            // Preserve the first failing locus and any partial VCF output.
            Err(_) if variants.len() > 1 => {
                for vc in variants.drain(..) {
                    let depth = Self::depths(std::slice::from_ref(&vc), readsContext)?[0];
                    self.apply(&vc, depth)?;
                }
            }
            Err(error) => return Err(error),
        }
        Ok(())
    }

    fn closeTool(mut self) -> HtsResult<()> {
        self.vcfWriter.close().map_err(internal)
    }
}

fn execute(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let (mut input, mut reference, mut index, mut variant, mut output) =
        (None, None, None, None, None);
    let mut parameters = BTreeMap::new();
    let specs = arguments(args, |name, value| {
        let key = match name {
            "V" | "variant" => return set_once(&mut variant, name, value),
            "O" | "output" => return set_once(&mut output, name, value),
            "I" | "input" => return set_once(&mut input, name, value),
            "R" | "reference" => return set_once(&mut reference, name, value),
            "read-index" => return set_once(&mut index, name, value),
            "OVI" | "create-output-variant-index" => "create-output-variant-index",
            "OVM" | "create-output-variant-md5" => "create-output-variant-md5",
            "LE" | "lenient" => "lenient",
            "sites-only-vcf-output" => "sites-only-vcf-output",
            "add-output-vcf-command-line" => "add-output-vcf-command-line",
            "disable-tool-default-read-filters" => "disable-tool-default-read-filters",
            _ => return Err(Failure(1, format!("{name} is not a recognized option"))),
        };
        if !matches!(value, "true" | "false") || parameters.insert(key, value.to_owned()).is_some()
        {
            return Err(Failure(1, format!("Invalid argument for {name}")));
        }
        Ok(())
    })?;
    let required = |name: &str| {
        Failure(
            1,
            format!("Argument {name} was missing: Argument '{name}' is required"),
        )
    };
    let output = output.ok_or_else(|| required("output"))?;
    let variant = variant.ok_or_else(|| required("variant"))?;
    let mut command = format!("{TOOL} --output {output} --variant {variant}");
    for i in &specs {
        command.push_str(&format!(" --intervals {i}"));
    }
    if let Some(path) = input {
        command.push_str(&format!(" --input {path}"));
    }
    if let Some(path) = index {
        command.push_str(&format!(" --read-index {path}"));
    }
    if let Some(path) = reference {
        command.push_str(&format!(" --reference {path}"));
    }
    let command = appendWalkerArguments(command, args, &mut parameters);
    let reference = reference.map(ReferenceContext::new).transpose()?;
    let mut reads = input
        .map(|bam| ReadsDataSource::open(bam, index))
        .transpose()?;
    if !Path::new(variant).exists() {
        let absolute = std::path::absolute(variant).map_err(user)?;
        return Err(user(format!(
            "Couldn't read file file://{}. Error was: It doesn't exist.",
            absolute.display()
        )));
    }
    let mut reader = VCFFileReader::withRequirement(variant, !specs.is_empty()).map_err(user)?;
    let header = reader.getHeader();
    let dictionary = header.getSequenceDictionary().map_err(user)?;
    let ranges = intervals(header, &specs)?;
    let readDictionary = reads
        .as_ref()
        .map(ReadsDataSource::getSequenceDictionary)
        .transpose()?;
    let refDictionary = reference
        .as_ref()
        .map(ReferenceContext::getSequenceDictionary)
        .transpose()?;
    if let (Some(r), Some(b)) = (refDictionary, readDictionary) {
        validateDictionaries("reference", &sequences(r)?, "reads", &sequences(b)?, false)?;
    }
    if let (Some(d), Some(v)) = (refDictionary.or(readDictionary), dictionary.as_ref()) {
        validateDictionaries(
            if refDictionary.is_some() {
                "reference"
            } else {
                "reads"
            },
            &sequences(d)?,
            "features",
            &sequences(v)?,
            false,
        )?;
    }
    // VariantWalkerBase prefers a real driving-VCF dictionary to the
    // reference and reads. An index-only dictionary has no sequence lengths.
    let dictionary = match dictionary {
        Some(d) if d.getSequences().iter().any(|s| s.getSequenceLength() != 0) => Some(d),
        other => refDictionary.or(readDictionary).cloned().or(other),
    };
    let mut tool = AnnotateVcfWithBamDepth::onTraversalStart(
        header,
        output,
        dictionary,
        &command,
        &parameters,
    )?;
    let filter = parameters
        .get("disable-tool-default-read-filters")
        .is_none_or(|v| v != "true");
    // Bound the number of resident records for heavily genotyped VCFs.
    let batch_size = (8192 / header.getGenotypeSamples().len().max(32)).max(1);
    let traversal = (|| -> HtsResult<()> {
        let mut batch: Vec<VariantContext> = Vec::with_capacity(batch_size);
        let mut context =
            ReadsContext::new(reads.as_mut(), None, filter.then_some(wellformedReadFilter));
        for i in 0..ranges.len().max(1) {
            let cursor = match ranges.get(i) {
                Some(region) => {
                    reader.query(region.getContig(), region.getStart(), region.getEnd())
                }
                None => reader.iterator(),
            }
            .map_err(user)?;
            for row in cursor {
                let vc = match row {
                    Ok(vc) => vc,
                    Err(error) => {
                        tool.applyBatch(&mut batch, &mut context)?;
                        return Err(user(error));
                    }
                };
                if i > 0 {
                    let prev = &ranges[i - 1];
                    if prev.getContig() == vc.getContig()
                        && prev.getStart() <= vc.getEnd()
                        && prev.getEnd() >= vc.getStart()
                    {
                        continue;
                    }
                }
                if batch.len() == batch_size
                    || batch.last().is_some_and(|last| {
                        last.getContig() != vc.getContig()
                            || vc.getStart() < last.getStart()
                            || vc.getStart().saturating_sub(last.getEnd()) > 16_384
                    })
                {
                    tool.applyBatch(&mut batch, &mut context)?;
                }
                batch.push(vc);
            }
            tool.applyBatch(&mut batch, &mut context)?;
        }
        Ok(())
    })();
    let close = tool.closeTool();
    traversal?;
    close?;
    reader.close().map_err(user)?;
    if let Some(reads) = reads {
        reads.close()?;
    }
    if let Some(reference) = reference {
        reference.close()?;
    }
    Ok(())
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(args))
}
