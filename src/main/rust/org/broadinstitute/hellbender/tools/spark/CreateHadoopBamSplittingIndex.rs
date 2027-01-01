//! GATK 4.7.0.0 CreateHadoopBamSplittingIndex for local BAM files.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, reader_error},
    read_input_argument_collection::{bindReadValidationStringency, READ_VALIDATION_STRINGENCY},
};
use ruhtsjdk::htsjdk::samtools::{
    seekablestream::SeekableFileStream,
    util::{
        BlockCompressedFilePointerUtil, FileExtensions, FormatUtil, RuntimeEOFException,
        RuntimeIOException,
    },
    BAMFileReaderError, BAMIndexer, BAMSBIIndexer, BamFileIoUtils, FileTruncatedException,
    SAMFileHeader, SAMFormatException, SBIIndexWriter, SamReader, SamReaderFactory,
    SamReaderFactoryOption, SortOrder, ValidationStringency,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::io::file::file_name;
use std::{
    ffi::OsStr,
    fs::File,
    io::{self, BufWriter},
    path::{Path, PathBuf},
    process::ExitCode,
};

pub const SPLITTING_INDEX_GRANULARITY_LONG_NAME: &str = "splitting-index-granularity";
pub const CREATE_BAI_LONG_NAME: &str = "create-bai";

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, false).required(),
    READ_VALIDATION_STRINGENCY,
    Spec::new("output", "O", false, false),
    Spec::new(SPLITTING_INDEX_GRANULARITY_LONG_NAME, "", false, false),
    Spec::new(CREATE_BAI_LONG_NAME, "", true, false),
];

#[cold]
fn io_error(_: io::Error) -> Failure {
    Failure(2, "Couldn't create splitting index".into())
}

pub fn doWork(args: &ParsedArguments<'_>) -> HtsResult<()> {
    doWorkBound(args, bind(args)?)
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<(Option<ValidationStringency>, i64)> {
    let readValidationStringency = bindReadValidationStringency(args)?;
    let granularity = match args.get(SPLITTING_INDEX_GRANULARITY_LONG_NAME) {
        None => SBIIndexWriter::<File>::DEFAULT_GRANULARITY,
        Some("null") => return Err(Failure(1,
            "Illegal argument value: Argument 'splitting-index-granularity' is not a nullable argument type.".into())),
        Some(text) => FormatUtil::new().parseLong(text).map_err(|_| Failure(1,
            format!("Argument splitting-index-granularity has a bad value: {text}. Failure constructing 'Long' from the string '{text}'.")))?,
    };
    Ok((readValidationStringency, granularity))
}

fn doWorkBound(
    args: &ParsedArguments<'_>,
    (readValidationStringency, granularity): (Option<ValidationStringency>, i64),
) -> HtsResult<()> {
    if granularity <= 0 {
        return Err(Failure(1, format!("Argument splitting-index-granularity has a bad value: {granularity}. Granularity must be > 0")));
    }
    // Both options are java.io.File fields. Do not resolve a file: string
    // as a URI. A cleared output selects the default alongside the input.
    let input = args.get("input").filter(|&v| v != "null").map(file_name);
    let inputBam = input.as_deref().map(Path::new);
    let output = args.get("output").filter(|&v| v != "null");
    let index = getOutputFile(output, inputBam, args.get("verbosity"))?;
    let inputBam = inputBam.ok_or_else(|| exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "java.io.File.getName()" because "inputBam" is null"#,
    ))?;
    if args.get(CREATE_BAI_LONG_NAME) == Some("true") {
        createBaiAndSplittingIndex(inputBam, &index, granularity, readValidationStringency)?;
    } else {
        createOnlySplittingIndex(inputBam, &index, granularity)?;
    }
    println!("Tool returned:\n0");
    Ok(())
}

fn createOnlySplittingIndex(inputBam: &Path, index: &Path, granularity: i64) -> HtsResult<()> {
    assertIsBam(inputBam)?;
    let input = SeekableFileStream::new(inputBam).map_err(io_error)?;
    let mut out = BufWriter::new(File::create(index).map_err(io_error)?);
    BAMSBIIndexer::createIndexFromStream(input, &mut out, granularity).map_err(|e| match e {
        // BinaryCodec preserves unchecked HTSJDK failures inside io::Error.
        // Only checked I/O becomes the user-facing splitting index error.
        BAMFileReaderError::Io(ref err)
            if err.get_ref().is_some_and(|cause| {
                cause.is::<SAMFormatException>()
                    || cause.is::<FileTruncatedException>()
                    || cause.is::<RuntimeEOFException>()
                    || cause.is::<RuntimeIOException>()
            }) =>
        {
            exception(e.className(), e)
        }
        BAMFileReaderError::Io(err) => io_error(err),
        _ => exception(e.className(), e),
    })?;
    out.into_inner().map_err(|e| io_error(e.into_error()))?;
    Ok(())
}

// IOUtils.replaceExtension uses FilenameUtils.removeExtension, including
// filenames starting with a dot, where Path::with_extension would append.
fn replaceExtension(index: &Path, extension: &str) -> PathBuf {
    let raw = index.to_string_lossy();
    let name = raw.rsplit(['/', '\\']).next().unwrap_or_default();
    let base = name
        .rsplit_once('.')
        .map_or(raw.len(), |(_, ext)| raw.len() - ext.len() - 1);
    PathBuf::from(format!("{}{extension}", &raw[..base]))
}

fn createBaiAndSplittingIndex(
    inputBam: &Path,
    index: &Path,
    granularity: i64,
    readValidationStringency: Option<ValidationStringency>,
) -> HtsResult<()> {
    assertIsBam(inputBam)?;
    let readValidationStringency = readValidationStringency.ok_or_else(|| exception(
        "java.lang.IllegalArgumentException",
        "null validationStringency not allowed",
    ))?;
    let mut factory = SamReaderFactory::makeDefault();
    factory
        .setValidationStringency(readValidationStringency)
        .setOption(SamReaderFactoryOption::INCLUDE_SOURCE_IN_RECORDS, true);
    let mut reader = factory.openPath(inputBam).map_err(|e| {
        if matches!(inputBam.try_exists(), Ok(false)) {
            return exception(
                "htsjdk.samtools.util.RuntimeIOException",
                format!(
                    "java.io.FileNotFoundException: {} (No such file or directory)",
                    inputBam.display()
                ),
            );
        }
        exception(e.className(), e)
    })?;
    let mut out = BufWriter::new(File::create(index).map_err(io_error)?);
    let header = reader.getSharedFileHeader().ok_or("Missing BAM header")?;
    assertBamIsCoordinateSorted(&header)?;
    {
        let mut indexer =
            SBIIndexWriter::withGranularity(&mut out, granularity).map_err(io_error)?;
        let mut bamIndexer =
            BAMIndexer::fromFile(replaceExtension(index, FileExtensions::BAI_INDEX), &header)
                .map_err(|e| exception(e.getClassName(), e))?;
        let mut nextStart = 0;
        for read in reader.index_records().map_err(reader_error)? {
            let read = read.map_err(reader_error)?;
            let (start, end) = read.offsets()
                .ok_or_else(|| exception("java.lang.NullPointerException", r#"Cannot invoke "htsjdk.samtools.BAMFileSpan.getFirstOffset()" because "filePointer" is null"#))?;
            indexer.processRecord(start).map_err(io_error)?;
            bamIndexer
                .processInput(&read)
                .map_err(|e| exception(e.getClassName(), e))?;
            nextStart = end;
        }
        let length = inputBam.metadata().map_err(io_error)?.len() as i64;
        if nextStart == 0 {
            nextStart = BlockCompressedFilePointerUtil::makeFilePointerAtStart(length)
                .map_err(|e| exception("java.lang.IllegalArgumentException", e))?;
        }
        indexer.finish(nextStart, length).map_err(io_error)?;
        bamIndexer
            .finish()
            .map_err(|e| exception(e.getClassName(), e))?;
    }
    out.into_inner().map_err(|e| io_error(e.into_error()))?;
    reader.close().map_err(reader_error)
}

fn assertBamIsCoordinateSorted(header: &SAMFileHeader) -> HtsResult<()> {
    if header.getSortOrder() != SortOrder::coordinate {
        return Err(Failure(
            2,
            "Bad input: Cannot create a .bai index for a file that isn't coordinate sorted.".into(),
        ));
    }
    Ok(())
}

fn assertIsBam(inputBam: &Path) -> HtsResult<()> {
    if !BamFileIoUtils::isBamFile(Some(inputBam)) {
        let name = inputBam.file_name().unwrap_or_default().to_string_lossy();
        let extension = name.rsplit_once('.').map_or("", |(_, extension)| extension);
        return Err(Failure(2, format!(
            "Bad input: A splitting index is only relevant for a bam file, but a file with extension {extension} was specified."
        )));
    }
    Ok(())
}

fn getOutputFile(
    suggestedOutput: Option<&str>,
    input: Option<&Path>,
    verbosity: Option<&str>,
) -> HtsResult<PathBuf> {
    if let Some(output) = suggestedOutput {
        let output = file_name(output);
        if !output.ends_with("bam.sbi") && !matches!(verbosity, Some("ERROR" | "FATAL" | "OFF")) {
            eprintln!("WARN CreateHadoopBamSplittingIndex - Creating a splitting index (SBI) with an extension that doesn't match bam.sbi.  Output file: {output}");
        }
        Ok(output.into())
    } else {
        let input = input.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.io.File.getPath()" because "input" is null"#,
        ))?;
        let mut name = input.as_os_str().to_owned();
        name.push(FileExtensions::SBI);
        Ok(name.into())
    }
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let usage = crate::main_program::ToolUsage::CreateHadoopBamSplittingIndex;
    crate::command_line_program_native::runFileCommandWithSetup(
        args,
        ARGUMENTS,
        usage,
        Some(("CreateHadoopBamSplittingIndex", crate::tool_status::ToolStatus::Beta)),
        bind,
        |args, bound| {
            // Granularity is checked in doWork, after startup and the beta warning.
            doWorkBound(args, bound).inspect_err(|error| {
                if error.0 == 1 {
                    usage.print_parse_error_usage();
                }
            })
        },
    )
}
