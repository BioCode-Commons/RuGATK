//! Shared queryname SAM input and output for the GATK 4.7.0.0 QC walkers.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    read_walker_native::open_reader,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        FactorySAMFileWriter, FactorySamReader, SAMFileHeader, SAMFileWriterFactory,
        SAMProgramRecord, SAMRecordError, SAMWriterError, SamReader, SamReaderError,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{ffi::OsStr, fmt::Display, path::Path, process::ExitCode};
pub(crate) fn sam_error(e: SAMRecordError) -> Failure {
    exception(e.className(), e)
}

#[cold]
#[track_caller]
pub(crate) fn exception(class: &str, message: impl Display) -> Failure {
    Failure(
        3,
        format!(
            "{class}: {message}\nRust source: {}",
            std::panic::Location::caller()
        ),
    )
}

pub(crate) fn reader_error(err: SamReaderError) -> Failure {
    exception(err.className(), err)
}
pub(crate) fn writer_error(err: SAMWriterError) -> Failure {
    exception(err.className(), err)
}

pub(crate) fn unsupported(message: &str) -> Failure {
    Failure(
        69,
        format!("Queryname SAM: {message} is unsupported in the JVM-free build"),
    )
}

// Barclay serializes explicitly set fields in declaration order, then the defaults.
// None denotes a field with no default string in the @PG CL attribute.
fn getCommandLine(tool: &str, args: &ParsedArguments<'_>) -> String {
    let mut command = tool.to_owned();
    let mut defaults = String::new();
    let mapping = tool == "PrintDistantMates"
        && args
            .values("read-filter")
            .iter()
            .chain(args.values("inverted-read-filter"))
            .any(|s| s == "MappingQualityReadFilter");
    for (key, default) in [
        ("unmapped-sam", None),
        ("output", None),
        ("read-tags", None),
        ("intervals", None),
        ("exclude-intervals", None),
        ("interval-set-rule", Some("UNION")),
        ("interval-padding", Some("0")),
        ("interval-exclusion-padding", Some("0")),
        ("interval-merging-rule", Some("ALL")),
        ("input", None),
        ("read-index", None),
        ("read-validation-stringency", Some("SILENT")),
        ("reference", None),
        ("seconds-between-progress-updates", Some("10.0")),
        ("disable-sequence-dictionary-validation", Some("false")),
        ("create-output-bam-index", Some("true")),
        ("create-output-bam-md5", Some("false")),
        ("output-cram-version", Some("3.1")),
        ("create-output-variant-index", Some("true")),
        ("create-output-variant-md5", Some("false")),
        ("max-variants-per-shard", Some("0")),
        ("lenient", Some("false")),
        ("add-output-sam-program-record", Some("true")),
        ("add-output-vcf-command-line", Some("true")),
        ("cloud-prefetch-buffer", Some("40")),
        ("cloud-index-prefetch-buffer", Some("-1")),
        ("disable-bam-index-caching", Some("false")),
        ("sites-only-vcf-output", Some("false")),
        ("tmp-dir", None),
        ("verbosity", Some("INFO")),
        ("QUIET", Some("false")),
        ("help", Some("false")),
        ("version", Some("false")),
        ("showHidden", Some("false")),
        ("use-jdk-deflater", Some("false")),
        ("use-jdk-inflater", Some("false")),
        ("gcs-max-retries", Some("20")),
        ("gcs-project-for-requester-pays", Some("")),
        ("read-filter", None),
        ("inverted-read-filter", None),
        ("disable-read-filter", None),
        ("disable-tool-default-read-filters", Some("false")),
        (
            "mate-too-distant-length",
            (tool == "PrintDistantMates").then_some("1000"),
        ),
        ("minimum-mapping-quality", mapping.then_some("10")),
        ("maximum-mapping-quality", None),
    ] {
        let values = args.values(key);
        if values.is_empty() {
            if let Some(value) = default {
                defaults.push_str(&format!(" --{key} {value}"));
            }
        } else {
            for value in values {
                if matches!(
                    key,
                    "mate-too-distant-length"
                        | "interval-padding"
                        | "interval-exclusion-padding"
                        | "minimum-mapping-quality"
                        | "maximum-mapping-quality"
                ) {
                    use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
                    if let Ok(number) = parseInt(&JStr::from(value.as_str())) {
                        command.push_str(&format!(" --{key} {number}"));
                        continue;
                    }
                }
                command.push_str(&format!(" --{key} {value}"));
            }
        }
    }
    command.push_str(&defaults);
    command
}

fn getHeaderForSAMWriter(
    tool: &str,
    mut header: SAMFileHeader,
    args: &ParsedArguments<'_>,
) -> HtsResult<SAMFileHeader> {
    if args.get("add-output-sam-program-record") != Some("false") {
        let name = format!("GATK {tool}");
        let mut id = name.clone();
        let mut count = 1;
        while header.getProgramRecord(id.as_str()).is_some() {
            id = format!("{name}.{count}");
            count += 1;
        }
        let mut pg = SAMProgramRecord::new(id);
        pg.setProgramVersion(Some("4.7.0.0"));
        pg.setCommandLine(Some(&getCommandLine(tool, args)));
        pg.setProgramName(Some(&name));
        header
            .addProgramRecord(pg)
            .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
    }
    Ok(header)
}

pub(crate) fn createSAMWriter(
    tool: &str,
    presorted: bool,
    header: SAMFileHeader,
    args: &ParsedArguments<'_>,
) -> HtsResult<FactorySAMFileWriter<'static>> {
    let path = Path::new(args.get("output").expect("required output"));
    let reference = args.get("reference").map(Path::new);
    if path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("cram"))
    {
        if reference.is_none() {
            return Err(Failure(2, "A reference file is required when using CRAM files.  A reference is specified with the -R command line argument.".into()));
        }
        return Err(unsupported("CRAM output"));
    }
    let header = getHeaderForSAMWriter(tool, header, args)?;
    let mut factory = SAMFileWriterFactory::new();
    // GATKConfig.samjdk_compression_level() and the packaged launcher
    // choose 2 before HTSJDK initializes its static defaults.
    factory.setCompressionLevel(2);
    // ReadUtils skips index creation for queryname-sorted outputs.
    if tool == "PrintDistantMates" {
        factory.setUseAsyncIo(true);
    }
    let index = tool == "PrintDistantMates"
        && header.getSortOrder() == ruhtsjdk::htsjdk::samtools::SortOrder::coordinate
        && args.get("create-output-bam-index") != Some("false");
    factory
        .setCreateIndex(index)
        .setCreateMd5File(args.get("create-output-bam-md5") == Some("true"));
    if let Some(tmp) = args.get("tmp-dir") {
        factory.setTempDirectory(Some(Path::new(tmp)));
    }
    factory
        .makeWriter(header, presorted, path, reference)
        .map_err(writer_error)
}

// For disposable local BAM readers, overlap independent BGZF members only.
// A single core, small or non-regular inputs, existing output paths and
// alternate output formats retain the regular reader. The reader itself
// requires SILENT, an unfiltered scan, and a synchronous local file.
pub(crate) fn prepareSAMInput(
    reader: &mut FactorySamReader<'_>,
    args: &ParsedArguments<'_>,
    input: &str,
    streams: usize,
) {
    let Some(output) = args.get("output").map(Path::new) else {
        return;
    };
    if !output
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("sam"))
        || !matches!(output.try_exists(), Ok(false))
        || !Path::new(input)
            .metadata()
            .is_ok_and(|m| m.is_file() && m.len() >= 1 << 20)
    {
        return;
    }
    let cpus = std::thread::available_parallelism().map_or(1, usize::from);
    let workers = (cpus - 1) / streams;
    if workers > 0 {
        reader.prepare_bam_inflate_ahead(workers.min(2));
    }
}

pub(crate) fn openAligned(
    args: &ParsedArguments<'_>,
) -> HtsResult<(FactorySamReader<'static>, SAMFileHeader)> {
    let input = match args.values("input") {
        [] => {
            return Err(exception(
                "org.broadinstitute.hellbender.exceptions.GATKException",
                "Attempted to retrieve null reads!",
            ))
        }
        [input] => input,
        _ => return Err(unsupported("multiple aligned input files")),
    };
    let stringency = args.get("read-validation-stringency").unwrap_or("SILENT");
    if !matches!(stringency, "STRICT" | "LENIENT" | "SILENT") {
        return Err(Failure(1, format!("Argument read-validation-stringency has a bad value: {stringency}. '{stringency}' is not a valid value for ValidationStringency. Allowed values are Possible values: {{STRICT, LENIENT, SILENT}} ")));
    }
    if args.values("read-index").len() > 1 {
        return Err(unsupported("multiple aligned input indices"));
    }
    let input_error = |e: String| Failure(2, e);
    let ref_source = args
        .get("reference")
        .map(HtsPath::new)
        .transpose()
        .map_err(|e| input_error(e.to_string()))?;
    let ref_path = ref_source
        .as_ref()
        .map(IOPath::toPath)
        .transpose()
        .map_err(|e| input_error(e.to_string()))?;
    let reference = ref_path
        .map(crate::gatk_tool_native::initialize_reference)
        .transpose()?;
    let aligned = open_reader(
        input,
        args.get("read-index"),
        ref_path,
        stringency,
        args.get("disable-bam-index-caching") != Some("true"),
    )?;
    // Java File.lastModified() is 0 for an explicitly named missing index.
    // A sequential scan still proceeds. The normal stale-file warning for
    // existing indices is handled by RuHTSJDK itself.
    if let Some(index) = args.get("read-index") {
        if Path::new(input)
            .extension()
            .is_some_and(|e| e.eq_ignore_ascii_case("bam"))
            && Path::new(index).try_exists().is_ok_and(|exists| !exists)
        {
            if let (Ok(index), Ok(bam)) = (std::path::absolute(index), std::path::absolute(input)) {
                eprintln!(
                    "WARNING: BAM index file {} is older than BAM {}",
                    index.display(),
                    bam.display()
                );
            }
        }
    }
    let header = aligned
        .getFileHeader()
        .ok_or("Missing read header")?
        .tryClone()
        .map_err(|e| exception(e.className(), e))?;
    if let Some(reference) = &reference {
        if args.get("disable-sequence-dictionary-validation") != Some("true") {
            let reads = header
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .map(|s| {
                    (
                        s.getSequenceName().unwrap_or_default().to_owned(),
                        s.getSequenceLength(),
                    )
                })
                .collect::<Vec<_>>();
            let is_cram = HtsPath::new(input)
                .map_err(|e| input_error(e.to_string()))?
                .isCram();
            crate::sequence_dictionary_utils::validateDictionaries(
                "reference",
                reference,
                "reads",
                &reads,
                is_cram,
            )?;
        }
    }
    Ok((aligned, header))
}

pub(crate) fn run_cli(
    args: &[impl AsRef<OsStr>],
    options: &[Spec<'static>],
    execute: impl FnOnce(&ParsedArguments<'_>) -> HtsResult<()>,
) -> ExitCode {
    let run = || -> HtsResult<()> {
        let tokens = args
            .iter()
            .map(|s| {
                s.as_ref()
                    .to_str()
                    .map(str::to_owned)
                    .ok_or("Invalid UTF-8 argument")
            })
            .collect::<Result<Vec<_>, _>>()?;
        let parsed = CommandLineArgumentParser::new(options)
            .parseArguments(&tokens)
            .map_err(|e| Failure(1, e.to_string()))?;
        #[cfg(feature = "gkl-bgzf")]
        if parsed.get("use-jdk-deflater") != Some("true") {
            return crate::gkl_bgzf::run(|| execute(&parsed));
        }
        #[cfg(feature = "htsjdk-libdeflate")]
        return crate::gkl_bgzf::run_htsjdk(|| execute(&parsed));
        #[cfg(not(feature = "htsjdk-libdeflate"))]
        execute(&parsed)
    };
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            if matches!(err.0, 1 | 2) {
                let rule =
                    "***********************************************************************";
                eprintln!("{rule}\n\nA USER ERROR has occurred: {err}\n\n{rule}");
                eprintln!("Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.");
            } else {
                eprintln!("{err}");
            }
            ExitCode::from(err.0)
        }
    }
}
