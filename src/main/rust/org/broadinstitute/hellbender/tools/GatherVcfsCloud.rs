//! Gather ordinary local VCFs and BGZF-compressed VCF shards as GATK 4.7.0.0 does.
#![allow(non_snake_case)]
use crate::{
    command_line_program_native::{infoEnabled, runFileCommandWithSetup, warnEnabled},
    failure::{Failure, HtsResult},
    main_program::ToolUsage,
    progress_logger::ProgressLogger,
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{
            BlockCompressedInputStream, BlockCompressedOutputStream,
            BlockCompressedStreamConstants, FileTermination, IOUtil, Locatable,
        },
        SAMSequenceDictionary,
    },
    tribble::TribbleException,
    variant::{
        variantcontext::{
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
            VariantContextComparator,
        },
        vcf::{VCFCodec, VCFHeaderVersion, VCFStreamReader, VCFStreamRecord},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    ffi::OsStr,
    fs::File,
    io::{self, Read, Seek, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

pub const IGNORE_SAFETY_CHECKS_LONG_NAME: &str = "ignore-safety-checks";
pub const GATHER_TYPE_LONG_NAME: &str = "gather-type";

const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new("input", "I", false, true).required(),
    Spec::new("output", "O", false, false).required(),
    Spec::new("cloud-prefetch-buffer", "CPB", false, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new(GATHER_TYPE_LONG_NAME, "", false, false),
    Spec::new("progress-logger-frequency", "", false, false),
    Spec::new(IGNORE_SAFETY_CHECKS_LONG_NAME, "", true, false),
    Spec::new("disable-contig-ordering-check", "", true, false),
];

#[derive(Clone, Copy, PartialEq)]
pub enum GatherType {
    BLOCK,
    CONVENTIONAL,
    AUTOMATIC,
}

#[cold]
#[track_caller]
fn io_error(error: io::Error) -> Failure {
    if let Some(e) = error
        .get_ref()
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        return exception(e.getClassName(), e);
    }
    exception("htsjdk.samtools.util.RuntimeIOException", error)
}
#[cold]
#[track_caller]
fn illegal(error: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", error)
}
fn uri(path: &Path) -> HtsResult<String> {
    let abs = std::path::absolute(path).map_err(|e| io_error(e))?;
    HtsPath::new(&abs.to_string_lossy())
        .map(|p| p.getURI().to_owned())
        .map_err(|e| illegal(e))
}
fn getReaderFromVCFUri(path: &Path) -> HtsResult<VCFStreamReader> {
    // Always request VCF text, even if the filename ends in ".bcf".
    VCFStreamReader::openText(path, None, false).map_err(|error| {
        if let Some(e) = error
            .get_ref()
            .and_then(|e| e.downcast_ref::<TribbleException>())
        {
            // The JDK reports the missing local path in NoSuchFileException.
            if e.getCause()
                .and_then(|c| c.downcast_ref::<io::Error>())
                .is_some_and(|cause| cause.kind() == io::ErrorKind::NotFound)
            {
                if let (Ok(name), Ok(source)) = (std::path::absolute(path), uri(path)) {
                    return exception(
                        e.getClassName(),
                        format!(
                            "Unable to parse header with error: {}, for input source: {source}",
                            name.display()
                        ),
                    );
                }
            }
        }
        io_error(error)
    })
}
fn areAllBlockCompressed(paths: &[PathBuf]) -> bool {
    paths.iter().all(|p| {
        !p.to_string_lossy().ends_with(".bcf") && IOUtil::hasBlockCompressedExtensionPath(p)
    })
}
fn canBlockCopy(inputs: &[PathBuf], output: &PathBuf) -> bool {
    areAllBlockCompressed(inputs) && areAllBlockCompressed(std::slice::from_ref(output))
}

// Only contig and start are used by VariantContextComparator. Retain those
// coordinates because VariantContextWriter.add consumes its VariantContext.
struct Position {
    contig: String,
    start: i32,
}
impl Position {
    fn new(vc: &VCFStreamRecord) -> Self {
        Self {
            contig: vc.getContig().unwrap_or_default().to_owned(),
            start: vc.getStart(),
        }
    }
    fn update(&mut self, vc: &VCFStreamRecord) {
        if self.contig != vc.getContig().unwrap_or_default() {
            self.contig.clear();
            self.contig.push_str(vc.getContig().unwrap_or_default());
        }
        self.start = vc.getStart();
    }
    fn before(
        &self,
        vc: &VCFStreamRecord,
        comparator: &VariantContextComparator,
        disableContigOrderingCheck: bool,
    ) -> HtsResult<bool> {
        if disableContigOrderingCheck {
            return Ok(
                self.contig != vc.getContig().unwrap_or_default() || self.start < vc.getStart()
            );
        }
        comparator
            .compare(self, vc)
            .map(|v| v < 0)
            .map_err(|e| exception(e.className(), e))
    }
}
impl Locatable for Position {
    fn getContig(&self) -> Option<&str> {
        Some(&self.contig)
    }
    fn getStart(&self) -> i32 {
        self.start
    }
    fn getEnd(&self) -> i32 {
        self.start
    }
}

fn assertSameSamplesAndValidOrdering(
    inputFiles: &[PathBuf],
    first: &VCFStreamReader,
    dictionary: Option<&SAMSequenceDictionary>,
    disableContigOrderingCheck: bool,
) -> HtsResult<()> {
    let dict = dictionary.ok_or_else(|| Failure(2, format!(
        "Bad input: The first VCF specified is missing the required sequence dictionary. This is required to perform validation.  You can skip this validation using --{IGNORE_SAFETY_CHECKS_LONG_NAME} but ignoring safety checks can result in invalid output."
    )))?;
    let comparator =
        VariantContextComparator::fromDictionary(dict).map_err(|e| exception(e.className(), e))?;
    let samples = first.getHeader().getGenotypeSamples();
    let mut previous: Option<(Position, &Path)> = None;
    for path in inputFiles {
        let mut reader = getReaderFromVCFUri(path)?;
        let header = reader.getHeader();
        let other = header
            .getSequenceDictionary()
            .map_err(|e| exception(e.className(), e))?
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Missing sequence dictionary",
                )
            })?;
        dict.assertSameDictionary(&other)
            .map_err(|e| exception("java.lang.AssertionError", e))?;
        let these = header.getGenotypeSamples();
        if samples != these {
            let unique = |a: &[String], b: &[String]| {
                let mut names = a.iter().filter(|n| !b.contains(n)).collect::<Vec<_>>();
                names.sort_unstable_by(|x, y| x.encode_utf16().cmp(y.encode_utf16()));
                names.dedup();
                names
                    .into_iter()
                    .map(String::as_str)
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            return Err(illegal(format!(
                "VCFs do not have identical sample lists. Samples unique to first file: [{}]. Samples unique to {}: [{}].",
                unique(samples, these), uri(path)?, unique(these, samples),
            )));
        }
        let mut iter = reader.iterator().map_err(|e| io_error(e))?;
        if let Some(vc) = iter.next().transpose().map_err(|e| io_error(e))? {
            if let Some((last, file)) = &previous {
                if !last.before(&vc, &comparator, disableContigOrderingCheck)? {
                    return Err(illegal(format!(
                        "First record in file {} is not after first record in previous file {}",
                        uri(path)?,
                        uri(file)?,
                    )));
                }
            }
            previous = Some((Position::new(&vc), path));
        }
        iter.close();
        drop(iter);
        reader.close().map_err(|e| io_error(e))?;
    }
    Ok(())
}

fn gatherConventionally(
    sequenceDictionary: Option<SAMSequenceDictionary>,
    createIndex: bool,
    inputFiles: &[PathBuf],
    outputFile: &Path,
    disableContigOrderingCheck: bool,
    progressLoggerFrequency: i32,
    info: bool,
) -> HtsResult<()> {
    let mut builder = VariantContextWriterBuilder::new();
    builder
        .setOutputFile(outputFile)
        .map_err(|e| io_error(e))?
        .setReferenceDictionary(sequenceDictionary)
        .modifyOption(Options::INDEX_ON_THE_FLY, createIndex);
    let mut out = builder.build().map_err(|e| io_error(e))?;
    // Java checks the period on the first progress.record, after out.add.
    // A period of zero must not fail on an empty file or mask a write error.
    let mut progress = ProgressLogger::withFrequency(
        move |message| {
            if info {
                eprintln!("INFO  GatherVcfsCloud - {message}");
            }
        },
        progressLoggerFrequency,
    );
    let result = (|| -> HtsResult<()> {
        let mut previous: Option<Position> = None;
        let mut lastFile = &inputFiles[0];
        let mut comparator = None;
        for f in inputFiles {
            let mut reader = getReaderFromVCFUri(f)?;
            let source = reader.getHeader().clone();
            let mut fallback: Option<VCFCodec> = None;
            if comparator.is_none() {
                let header = reader.getHeader();
                out.writeHeader(header).map_err(|e| io_error(e))?;
                comparator = Some(
                    VariantContextComparator::fromHeaderLines(header.getContigLines())
                        .map_err(|e| exception(e.className(), e))?,
                );
            }
            let mut iter = reader.iterator().map_err(|e| io_error(e))?;
            let mut first = true;
            for vc in iter.by_ref() {
                let vc = vc.map_err(|e| io_error(e))?;
                if first {
                    if let Some(last) = &previous {
                        if !last.before(
                            &vc,
                            comparator.as_ref().unwrap(),
                            disableContigOrderingCheck,
                        )? {
                            let (current, earlier) = if disableContigOrderingCheck {
                                (
                                    format!("start position {}", vc.getStart()),
                                    format!("start position {}", last.start),
                                )
                            } else {
                                (
                                    format!(
                                        "{}:{}",
                                        vc.getContig().unwrap_or_default(),
                                        vc.getStart()
                                    ),
                                    format!("{}:{}", last.contig, last.start),
                                )
                            };
                            return Err(exception("java.lang.IllegalStateException", format!(
                                "First variant in file {} is at {current} but last variant in earlier file {} is at {earlier}",
                                uri(f)?, uri(lastFile)?,
                            )));
                        }
                    }
                    first = false;
                }
                if let Some(last) = &mut previous {
                    last.update(&vc);
                } else {
                    previous = Some(Position::new(&vc));
                }
                match vc {
                    VCFStreamRecord::Parsed(parsed) => out.add(*parsed).map_err(|e| io_error(e))?,
                    ref block @ VCFStreamRecord::ReferenceBlock { ref line, .. } => {
                        if !out
                            .tryWriteReferenceBlock(block, &source)
                            .map_err(|e| io_error(e))?
                        {
                            if fallback.is_none() {
                                let version = source
                                    .getVCFHeaderVersion()
                                    .unwrap_or(VCFHeaderVersion::VCF4_2);
                                let mut codec = VCFCodec::default();
                                codec
                                    .setVCFHeader(source.clone(), version)
                                    .map_err(|e| illegal(e))?;
                                fallback = Some(codec);
                            }
                            let parsed = fallback
                                .as_mut()
                                .unwrap()
                                .decode(line)
                                .map_err(|e| illegal(e))?
                                .ok_or_else(|| illegal("Unexpected empty reference block"))?;
                            out.add(parsed).map_err(|e| io_error(e))?;
                        }
                    }
                }
                let progress = progress
                    .as_mut()
                    .map_err(|message| exception("java.lang.ArithmeticException", *message))?;
                let last = previous.as_ref().expect("Current position was recorded before writing");
                progress.recordPosition(Some(&last.contig), last.start);
            }
            iter.close();
            drop(iter);
            reader.close().map_err(|e| io_error(e))?;
            lastFile = f;
        }
        Ok(())
    })();
    let close = out.close().map_err(|e| io_error(e));
    result.and(close)
}

fn gatherWithBlockCopying(vcfs: &[PathBuf], output: &Path, warn: bool) -> HtsResult<()> {
    let mut out = File::create(output).map_err(|e| io_error(e))?;
    let terminator = BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK;
    let mut block = Vec::new();
    for (ordinal, f) in vcfs.iter().enumerate() {
        let mut stream = File::open(f).map_err(|e| io_error(e))?;
        let term = BlockCompressedInputStream::checkTermination(f).map_err(|e| io_error(e))?;
        if term == FileTermination::DEFECTIVE {
            return Err(Failure(2, format!(
                "Unknown file is malformed: {} does not have a valid GZIP block at the end of the file.",
                uri(f)?,
            )));
        }
        if ordinal != 0 {
            // Buffering would consume bytes from subsequent members. The file
            // cursor must stop exactly after the member containing the first row.
            let mut input = BlockCompressedInputStream::withBuffering(&mut stream, false);
            let mut lastByteNewline = true;
            let mut found = false;
            loop {
                let size = input.available().map_err(|e| io_error(e))?;
                if size <= 0 {
                    break;
                }
                block.resize(size as usize, 0);
                input.read_exact(&mut block).map_err(|e| io_error(e))?;
                let firstNonHeaderByteIndex = block.iter().position(|b| {
                    let newline = matches!(*b, b'\n' | b'\r');
                    let start = lastByteNewline && !newline && *b != b'#';
                    lastByteNewline = newline;
                    start
                });
                if let Some(start) = firstNonHeaderByteIndex {
                    let mut blockOut = BlockCompressedOutputStream::withCompressionLevel(
                        &mut out,
                        None,
                        crate::gkl_bgzf::SAMJDK_COMPRESSION_LEVEL,
                    )
                    .map_err(|e| io_error(e))?;
                    blockOut.write(&block[start..]).map_err(|e| io_error(e))?;
                    blockOut.flush().map_err(|e| io_error(e))?;
                    found = true;
                    break;
                }
            }
            if !found && warn {
                eprintln!("Scanned the entire file {} and found no variants", uri(f)?);
            }
        }
        let currentPos = stream.stream_position().map_err(|e| io_error(e))? as i64;
        let length = stream.metadata().map_err(|e| io_error(e))?.len() as i64;
        let skipLast = if term == FileTermination::HAS_TERMINATOR_BLOCK {
            terminator.len() as i64
        } else {
            0
        };
        IOUtil::transferByStream(&mut stream, &mut out, length - skipLast - currentPos)
            .map_err(|e| exception(e.className(), e))?;
    }
    out.write_all(&terminator).map_err(|e| io_error(e))
}

struct GatherOptions {
    gatherType: Option<GatherType>,
    progressLoggerFrequency: Option<i32>,
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<GatherOptions> {
    let number = |key: &str, default: i32| -> HtsResult<i32> {
        let Some(raw) = args.get(key) else {
            return Ok(default);
        };
        parseInt(&JStr::from(raw)).map_err(|_| Failure(1, format!(
            "Argument {key} has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'."
        )))
    };
    if args.get("cloud-prefetch-buffer") == Some("null") {
        return Err(Failure(1, "Illegal argument value: Argument 'CPB/cloud-prefetch-buffer' is not a nullable argument type.".into()));
    }
    let _cloudPrefetchBuffer = number("cloud-prefetch-buffer", 2)?;
    let gatherType = match args.get(GATHER_TYPE_LONG_NAME).unwrap_or("AUTOMATIC") {
        "BLOCK" => Some(GatherType::BLOCK),
        "CONVENTIONAL" => Some(GatherType::CONVENTIONAL),
        "AUTOMATIC" => Some(GatherType::AUTOMATIC),
        "null" => None,
        raw => return Err(Failure(1, format!(
            "Argument gather-type has a bad value: {raw}. '{raw}' is not a valid value for GatherType. Allowed values are Possible values: {{BLOCK, CONVENTIONAL, AUTOMATIC}} "
        ))),
    };
    // The boxed frequency is only unboxed by the conventional writer.
    let progressLoggerFrequency = match args.get("progress-logger-frequency") {
        Some("null") => None,
        _ => Some(number("progress-logger-frequency", 10000)?),
    };
    Ok(GatherOptions { gatherType, progressLoggerFrequency })
}

fn doWork(
    args: &ParsedArguments<'_>,
    options: GatherOptions,
) -> HtsResult<()> {
    let createIndex = args.get("create-output-variant-index") != Some("false");
    let ignoreSafetyChecks = args.get(IGNORE_SAFETY_CHECKS_LONG_NAME) == Some("true");
    let disableOrdering = args.get("disable-contig-ordering-check") == Some("true");
    let warn = warnEnabled();
    let inputPaths = args
        .values("input")
        .iter()
        .map(|name| {
            let f = HtsPath::new(name).map_err(|e| illegal(e))?;
            f.toPath()
                .map(Path::to_path_buf)
                .map_err(|_| Failure(69, "GatherVcfsCloud requires local inputs".into()))
        })
        .collect::<HtsResult<Vec<_>>>()?;
    // The output is a File, so an explicit null clears it. Preserve the
    // input-readability checks before validating the destination.
    let output = args.get("output").filter(|&s| s != "null").map(PathBuf::from);
    if !ignoreSafetyChecks {
        for f in &inputPaths {
            IOUtil::assertFileIsReadable(f).map_err(|e| exception(e.className(), e))?;
        }
    }
    IOUtil::assertFileIsWritableNullable(output.as_deref()).map_err(|e| exception(e.className(), e))?;
    let output = output.expect("IOUtil rejected a cleared destination");
    let first_path = inputPaths
        .first()
        .ok_or_else(|| Failure(1, "Argument 'input' is required.".into()))?;
    let mut first = getReaderFromVCFUri(first_path)?;
    let dict = first
        .getHeader()
        .getSequenceDictionary()
        .map_err(|e| exception(e.className(), e))?;
    if createIndex && dict.is_none() {
        return Err(Failure(
            2,
            "In order to index the resulting VCF, the input VCFs must contain ##contig lines."
                .into(),
        ));
    }
    if !ignoreSafetyChecks {
        assertSameSamplesAndValidOrdering(&inputPaths, &first, dict.as_ref(), disableOrdering)?;
    }
    first.close().map_err(|e| io_error(e))?;
    let block = match options.gatherType {
        Some(GatherType::AUTOMATIC) => canBlockCopy(&inputPaths, &output),
        Some(GatherType::BLOCK) if !canBlockCopy(&inputPaths, &output) => {
            return Err(Failure(2, "Bad input: Requested block copy but some files are not bgzipped, all inputs and the output must be bgzipped to block copy".into()));
        }
        Some(GatherType::BLOCK) => true,
        Some(GatherType::CONVENTIONAL) => false,
        None => return Err(exception("java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.tools.GatherVcfsCloud$GatherType.ordinal()" because "this.gatherType" is null"#)),
    };
    if block {
        if createIndex && warn {
            eprintln!(
                "Index creation not currently supported when gathering block compressed VCFs."
            );
        }
        gatherWithBlockCopying(&inputPaths, &output, warn)
    } else {
        gatherConventionally(
            dict,
            createIndex,
            &inputPaths,
            &output,
            disableOrdering,
            options.progressLoggerFrequency.ok_or_else(|| exception(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.progressLoggerFrequency" is null"#,
            ))?,
            infoEnabled(),
        )
    }
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    // The launcher level applies to generated BGZF members and the index.
    runFileCommandWithSetup(args, ARGUMENTS, ToolUsage::GatherVcfsCloud, None, bind, doWork)
}
