//! Local single-driver variant traversal, validation and VCF writer setup.
#![allow(non_snake_case)]
use crate::{
    abstract_concordance_walker::getDateTimeForDisplay,
    failure::{Failure, HtsResult},
    feature_data_source_native::variant_track::FeatureDataSource,
    gatk_tool_native::sequences,
    queryname_sam::{exception, getCommandLineWith, run_cli_with_level},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::{checkIndex, resolveIntervals},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{util::RuntimeIOException, SAMSequenceDictionary, SAMSequenceRecord},
    variant::{
        variantcontext::{
            writer::{Options, OutputType, VariantContextWriter, VariantContextWriterBuilder},
            VariantContext,
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderFields, VCFHeaderLine, VCFMetadataLine,
            VCFReader, VCFSimpleHeaderLine,
        },
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{ffi::OsStr, fmt::Display, process::ExitCode};

// VariantWalkerBase.initializeFeatures also applies this lookahead to
// resource VCFs. Using the generic 1 kb window changes when errors surface.
pub(crate) const DEFAULT_DRIVING_VARIANTS_LOOKAHEAD_BASES: i32 = 100_000;
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("variant", "V", false, false).required().taggable(),
    Spec::new("reference", "R", false, false).taggable(),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("disable-sequence-dictionary-validation", "", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new("create-output-variant-md5", "OVM", true, false),
    Spec::new("sites-only-vcf-output", "", true, false),
    Spec::new("lenient", "", true, false),
    Spec::new("add-output-vcf-command-line", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("tmp-dir", "", false, true),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

#[track_caller]
pub(crate) fn internal(error: impl Display) -> Failure {
    Failure(3, format!("{error}\nRust source: {}", std::panic::Location::caller()))
}

pub(crate) fn writerError(error: std::io::Error) -> Failure {
    use ruhtsjdk::htsjdk::variant::vcf::VCFEncoderError;
    if let Some(cause) = error.get_ref().and_then(|e| e.downcast_ref::<VCFEncoderError>()) {
        return exception(cause.className(), cause);
    }
    internal(error)
}

pub(crate) fn enabled(args: &ParsedArguments<'_>, name: &str, default: bool) -> bool {
    args.get(name).map_or(default, |v| v == "true")
}

// Barclay renders explicitly supplied values before all defaults. The
// FeatureInput display includes the tag's name in addition to the tagged key.
fn getCommandLine(
    args: &ParsedArguments<'_>,
    tool: &str,
    options: &[(&str, Option<&str>)],
) -> HtsResult<String> {
    let mut command = tool.to_owned();
    let mut defaults = Vec::new();
    for &(name, default) in options.iter().chain(std::iter::once(&("variant", None))) {
        if !args.has(name) {
            defaults.push((name, default));
            continue;
        }
        for (value, tag) in args.values(name).iter().zip(args.tags(name)) {
            let tag = tag.as_ref().map(|s| ParsedArgument::of(name, s)).transpose()
                .map_err(|e| Failure(1, e.to_string()))?;
            command.push_str(" --");
            if let Some(t) = &tag {
                command.push_str(&t.getDisplayString(name));
            } else {
                command.push_str(name);
            }
            command.push(' ');
            match name {
                "variant" => {
                    command.push_str(value);
                    if let Some(t) = &tag {
                        command.push_str(&t.getDisplayString(""));
                    }
                }
                "resource" | "germline-resource" | "mask" | "supporting-callsets" => {
                    if let Some(t) = &tag {
                        command.push_str(&t.name);
                        command.push(':');
                    }
                    let path = HtsPath::new(value).map_err(user)?;
                    command.push_str(path.getURIPath().unwrap_or(value));
                }
                "snp-tranche" | "indel-tranche" | "max-germline-probability"
                | "global-prior-snp" | "global-prior-indel" | "de-novo-prior" => {
                    let number = double::parseDouble(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&double::toString(number));
                }
                "min-indel-spacing" | "cluster-size" | "cluster-window-size" | "mask-extension"
                | "min-sample-count" | "genomicsdb-max-alternate-alleles"
                | "max-leading-bases" | "max-indel-length" | "num-reference-samples-if-no-call" | "break-bands-at-multiples-of" => {
                    let number = rupicard_jdk::java::lang::integer::parseInt(&JStr::from(value.as_str()))
                        .map_err(|e| Failure(1, e.to_string()))?;
                    command.push_str(&number.to_string());
                }
                _ => command.push_str(value),
            }
        }
    }
    defaults.extend([
        ("intervals", None), ("exclude-intervals", None), ("interval-set-rule", Some("UNION")),
        ("interval-padding", Some("0")), ("interval-exclusion-padding", Some("0")),
        ("interval-merging-rule", Some("ALL")), ("read-validation-stringency", Some("SILENT")),
        ("reference", None), ("sequence-dictionary", None), ("seconds-between-progress-updates", Some("10.0")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("create-output-bam-index", Some("true")), ("create-output-bam-md5", Some("false")),
        ("output-cram-version", Some("3.1")), ("create-output-variant-index", Some("true")),
        ("create-output-variant-md5", Some("false")), ("max-variants-per-shard", Some("0")),
        ("lenient", Some("false")), ("add-output-sam-program-record", Some("true")),
        ("add-output-vcf-command-line", Some("true")), ("cloud-prefetch-buffer", Some("40")),
        ("cloud-index-prefetch-buffer", Some("-1")), ("disable-bam-index-caching", Some("false")),
        ("sites-only-vcf-output", Some("false")), ("tmp-dir", None),
    ]);
    let mut command = getCommandLineWith(&command, args, &defaults);
    if tool == "CombineGVCFs" {
        command.push_str(" --disable-tool-default-annotations false --enable-all-annotations false --allow-old-rms-mapping-quality-annotation-data false");
    }
    Ok(command)
}

pub(crate) fn getDefaultToolVCFHeaderLines(
    lines: &mut Vec<VCFMetadataLine>,
    args: &ParsedArguments<'_>,
    tool: &str,
    options: &[(&str, Option<&str>)],
) -> HtsResult<()> {
    if enabled(args, "add-output-vcf-command-line", true) {
        let command = getCommandLine(args, tool, options)?;
        let mut fields = VCFHeaderFields::new();
        fields.insert("ID", tool);
        fields.insert("CommandLine", command.as_str());
        fields.insert("Version", "4.7.0.0");
        fields.insert("Date", getDateTimeForDisplay()?);
        lines.push(VCFHeaderLine::new("source", tool).map_err(internal)?.into());
        lines.push(VCFSimpleHeaderLine::fromFields("GATKCommandLine", fields).map_err(internal)?.into());
    }
    Ok(())
}

pub(crate) struct VariantWalkerBase {
    reader: VCFFileReader,
    dictionary: Option<SAMSequenceDictionary>,
    ranges: Vec<SimpleInterval>,
}

impl VariantWalkerBase {
    pub(crate) fn new(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
    ) -> HtsResult<Self> {
        Self::newWithDictionary(args, resources, None, |driving, reference| {
            // Prefer the driving VCF unless its contigs are known solely
            // from an index. In that case prefer a full reference dictionary.
            Ok(driving.filter(|d| d.getSequences().iter().any(|seq|
                seq.getSequenceLength() != SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH))
                .or(reference).or(driving).cloned())
        })
    }

    pub(crate) fn newWithDictionary(
        args: &ParsedArguments<'_>,
        resources: &mut Vec<FeatureDataSource>,
        master: Option<&SAMSequenceDictionary>,
        best: impl Fn(Option<&SAMSequenceDictionary>, Option<&SAMSequenceDictionary>)
            -> HtsResult<Option<SAMSequenceDictionary>>,
    ) -> HtsResult<Self> {
        let reference = args.get("reference").map(HtsPath::new).transpose().map_err(user)?;
        let reference = reference.as_ref().map(IOPath::toPath).transpose().map_err(user)?
            .map(ReferenceContext::new).transpose()?;
        for key in ["resource", "germline-resource", "dbsnp", "supporting-callsets"] {
            for (name, tag) in args.values(key).iter().zip(args.tags(key)) {
                resources.push(FeatureDataSource::new(name, tag.as_deref())?);
            }
        }
        let name = args.get("variant").unwrap();
        let input = HtsPath::new(name).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        if !path.try_exists().map_err(user)? {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", input.getURI())));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        let indexed = reader.isQueryable().map_err(user)?;
        checkIndex(name, args.tags("variant").first().and_then(Option::as_deref), indexed)?;
        let mut variantDictionary = reader.getHeader().getSequenceDictionary().map_err(user)?;
        if indexed && variantDictionary.as_ref().is_none_or(|d| d.getSequences().is_empty()) {
            variantDictionary = crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
                path, input.getURIString(),
            )?;
        }
        let reference = reference.as_ref().map(ReferenceContext::getSequenceDictionary).transpose()?;
        let validate = !enabled(args, "disable-sequence-dictionary-validation", false);
        let hasIntervals = args.has("intervals") || args.has("exclude-intervals");
        // Interval resolution calls the override before dictionary validation.
        // With no intervals, a master/feature mismatch takes precedence.
        let select = || best(variantDictionary.as_ref(), reference);
        let mut selected = None;
        let ranges = if hasIntervals {
            selected = Some(select()?);
            let specs = args.values("intervals").iter().map(String::as_str).collect::<Vec<_>>();
            let ranges = resolveIntervals(&specs, args, selected.as_ref().and_then(Option::as_ref)
                .ok_or_else(|| user("No sequence dictionary available"))?)?;
            if !indexed {
                return Err(user(format!("Input {name} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
            }
            ranges
        } else { Vec::new() };
        let mut features = Vec::new();
        if validate {
            for resource in resources {
                if let Some(d) = resource.reader.getHeader().getSequenceDictionary().map_err(user)? {
                    features.push(sequences(&d)?);
                }
            }
            if let Some(d) = &variantDictionary { features.push(sequences(d)?); }
            if let Some(m) = master {
                let names = sequences(m)?;
                if let Some(r) = reference {
                    validateDictionaries("master sequence dictionary", &names, "reference", &sequences(r)?, false)?;
                }
                for feature in &features {
                    validateDictionaries("master sequence dictionary", &names, "features", feature, false)?;
                }
            }
        }
        let dictionary = match selected { Some(d) => d, None => select()? };
        if validate {
            let refDict = reference.map(sequences).transpose()?;
            let bestDict = dictionary.as_ref().map(sequences).transpose()?;
            for feature in &features {
                if let Some(r) = &refDict {
                    validateDictionaries("reference", r, "features", feature, false)?;
                }
                if let Some(b) = &bestDict {
                    validateDictionaries("best available", b, "features", feature, false)?;
                }
            }
        }
        Ok(Self { reader, dictionary, ranges })
    }

    pub(crate) fn getBestAvailableSequenceDictionary(&self) -> Option<&SAMSequenceDictionary> {
        self.dictionary.as_ref()
    }

    pub(crate) fn getIntervals(&self) -> &[SimpleInterval] {
        &self.ranges
    }

    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        self.reader.getHeader()
    }

    pub(crate) fn createVCFWriter(
        &mut self,
        args: &ParsedArguments<'_>,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        Self::createVCFWriterWithDictionary(args, &mut self.dictionary)
    }

    pub(crate) fn createVCFWriterWithDictionary(
        args: &ParsedArguments<'_>,
        dictionary: &mut Option<SAMSequenceDictionary>,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        let output = HtsPath::new(args.get("output").unwrap()).map_err(user)?;
        let path = output.toPath().map_err(user)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder.clearOptions().setOutputPath(path).map_err(internal)?;
        if VariantContextWriterBuilder::determineOutputTypeFromFile(path).map_err(internal)?
            == OutputType::UNSPECIFIED
        {
            builder.setOutputFileType(OutputType::VCF).map_err(internal)?;
        }
        if enabled(args, "create-output-variant-index", true) {
            builder.setReferenceDictionary(dictionary.take()).setOption(Options::INDEX_ON_THE_FLY);
        }
        if enabled(args, "sites-only-vcf-output", false) { builder.setOption(Options::DO_NOT_WRITE_GENOTYPES); }
        if enabled(args, "lenient", false) { builder.setOption(Options::ALLOW_MISSING_FIELDS_IN_HEADER); }
        builder.setCreateMD5(enabled(args, "create-output-variant-md5", false));
        builder.build().map_err(|e| {
            if e.get_ref().is_some_and(|cause| cause.is::<RuntimeIOException>()) {
                exception("htsjdk.samtools.util.RuntimeIOException", e)
            } else { internal(e) }
        })
    }

    pub(crate) fn traverse(
        &mut self,
        mut apply: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let ranges = &self.ranges;
        for i in 0..ranges.len().max(1) {
            let mut cursor = match ranges.get(i) {
                Some(region) => self.reader.query(region.getContig(), region.getStart(), region.getEnd()),
                None => self.reader.iterator(),
            }.map_err(user)?;
            for row in cursor.by_ref() {
                let vc = row.map_err(user)?;
                if i > 0 {
                    let prev = &ranges[i-1];
                    if prev.getContig() == vc.getContig() && prev.getStart() <= vc.getEnd()
                        && prev.getEnd() >= vc.getStart() { continue; }
                }
                apply(vc)?;
            }
            cursor.close();
        }
        Ok(())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        self.reader.close().map_err(user)
    }
}

pub(crate) fn run_cli(
    args: &[impl AsRef<OsStr>],
    specific: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    let mut options = specific.to_vec();
    // Reference-dependent walkers may supply a required reference argument.
    options.extend(OPTIONS.iter().filter(|opt| !specific.iter().any(|s| s.name==opt.name)).copied());
    run_cli_with_level(args, &options, crate::gkl_bgzf::Level::Launcher, |parsed| {
        crate::command_line_program_native::withVerbosity(parsed.get("verbosity"), || {
            for warning in &parsed.warnings {
                eprintln!("WARN  NamedArgumentDefinition - {warning}");
            }
            execute(parsed)
        })
    })
}
