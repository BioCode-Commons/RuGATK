//! GATK 4.7.0.0 CompareBaseQualities — independent ordered streams.
#![allow(non_snake_case)]
use crate::{
    compare_matrix::{dimension, out_of_bounds, CompareMatrix},
    failure::{Failure, HtsResult},
    picard_command_line_program::{self as picard, PicardCommandLineProgram},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::IOUtil, FactorySamReader, ReadQualityInput, ReadQualityIterator, SamReader,
        SamReaderError, SamReaderFactory, ValidationStringency,
    },
};
use rupicard_barclay::argparser::{
    command_line_argument_parser::{
        ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
    },
    strict_boolean_converter::StrictBooleanConverter,
};
use std::{ffi::OsStr, fmt::Display, path::Path, process::ExitCode};

const OPTIONS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false),
    Spec::new("static-quantized-quals", "", false, true),
    Spec::new("round-down-quantized", "", true, false),
    Spec::new("throw-on-diff", "", true, false),
    picard::VALIDATION_STRINGENCY,
    picard::COMPRESSION_LEVEL,
    picard::MAX_RECORDS_IN_RAM,
    picard::CREATE_INDEX,
    picard::CREATE_MD5_FILE,
    picard::REFERENCE_SEQUENCE,
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];

fn bad_record(reason: impl Display) -> Failure {
    Failure(3, reason.to_string())
}

#[cold]
fn read_failure(error: SamReaderError) -> Failure {
    // CRAMReferenceRegion.fetchReferenceBasesByRegion reports an unavailable
    // fragment as InvalidData. Only that specific failure is a Java argument
    // error; corrupt streams retain their original I/O diagnostic.
    let class = match &error {
        SamReaderError::Io(e)
            if e.kind() == std::io::ErrorKind::InvalidData
                && e.to_string()
                    .starts_with("Failure getting reference bases for sequence ") =>
        {
            "java.lang.IllegalArgumentException"
        }
        _ => error.className(),
    };
    Failure(
        3,
        format!("{class}: {error}\nRust source: {}:{}", file!(), line!()),
    )
}

fn open_input(
    input: &str,
    reference: Option<&Path>,
    stringency: Option<ValidationStringency>,
) -> HtsResult<FactorySamReader<'static>> {
    let source = HtsPath::new(input).map_err(bad_record)?;
    let mut factory = SamReaderFactory::makeDefault();
    // Picard installs the reference even for SAM and BAM. A null FASTA
    // allows an embedded CRAM reference. The validation policy is checked
    // by SamReaderFactory.open only after referenceSequence succeeds.
    factory.referenceSequenceNullable(reference).map_err(|e| {
        let mut message = format!("{}: {e}", e.className());
        if let Some(path) = reference {
            if e.className() == "htsjdk.samtools.SAMException"
                && e.to_string().starts_with("Error opening file: ")
                && matches!(path.try_exists(), Ok(false))
            {
                message.push_str(&format!("\nCaused by: java.nio.file.NoSuchFileException: {}", path.display()));
            }
        }
        Failure(3, message)
    })?;
    let policy = stringency.ok_or_else(|| {
        Failure(3, "java.lang.IllegalArgumentException: null validationStringency not allowed".into())
    })?;
    factory.setValidationStringency(policy);
    let mut reader = factory
        .openPath(source.toPath().map_err(bad_record)?)
        .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
    // CompareBaseQualities only consumes each reader once. Retain validated
    // BAM attributes as packed bytes until a caller actually requests them.
    if policy == ValidationStringency::STRICT {
        reader.prepare_packed_bam_scan(0);
    }
    Ok(reader)
}

// The common Barclay parser accepts only named arguments. Keep its conversions
// and cardinality checks, while collecting the two @PositionalArguments here.
fn parse(args: &[impl AsRef<OsStr>]) -> HtsResult<(Vec<&str>, ParsedArguments<'static>)> {
    let mut files = Vec::new();
    let mut options = Vec::new();
    let mut tokens = args
        .iter()
        .map(|s| s.as_ref().to_str().ok_or("Invalid UTF-8 argument"))
        .collect::<Result<Vec<_>, _>>()?
        .into_iter()
        .peekable();
    while let Some(arg) = tokens.next() {
        if arg == "--" {
            files.extend(tokens);
            break;
        }
        if !arg.starts_with('-') || arg == "-" {
            files.push(arg);
            continue;
        }
        let name = arg;
        let alias = name.trim_start_matches('-');
        if alias.contains('=') {
            return Err(Failure(1, format!("Can't parse option name containing an embedded '=' ({alias})")));
        }
        let Some(spec) = OPTIONS
            .iter()
            .find(|s| s.name == alias || !s.short.is_empty() && s.short == alias)
        else {
            return Err(Failure(
                1,
                format!(
                    "{} is not a recognized option",
                    name.strip_prefix("--").unwrap_or(name)
                ),
            ));
        };
        options.push(name.to_owned());
        if !spec.flag
            || tokens
                .peek()
                .is_some_and(|s| StrictBooleanConverter::convert(s).is_some())
        {
            let v = tokens
                .next()
                .ok_or_else(|| Failure(1, format!("Option {alias} requires an argument")))?;
            options.push(v.to_owned());
        }
    }
    let parsed = CommandLineArgumentParser::new(OPTIONS)
        .parseArguments(&options)
        .map_err(|e| Failure(1, e.to_string()))?;
    crate::command_line_program_native::checkTempDir(parsed.get("tmp-dir"))?;
    Ok((files, parsed))
}

// BQSRReadTransformer.constructStaticQuantizedMapping. Only entries for legal SAM
// scores can be observed (CompareMatrix.add checks raw quality first). For q=a+k
// between adjacent integer levels a, a+d, the upper bin is selected exactly when
// 2*10^(-k/10) < 1+10^(-d/10). At k=1,2,3 the last satisfying integer d is
// 2, 5, 26 respectively; k>=4 always satisfies it. For q<=93 the nearest
// boundary is still >1e-13 away in probability space, far from binary64 ties.
// This computes the same integer bins without substituting a different pow().
pub(crate) fn constructStaticQuantizedMapping(
    mut levels: Vec<i32>,
    roundDown: bool,
) -> HtsResult<[u8; dimension]> {
    const MIN_USABLE_Q_SCORE: i32 = 6;
    const MAX_QUAL: i32 = 254;
    let mut mapping = std::array::from_fn(|i| i as u8);
    if levels.is_empty() {
        return Ok(mapping);
    }
    levels.sort_unstable();
    if let [only] = levels.as_slice() {
        mapping[MIN_USABLE_Q_SCORE as usize..].fill(*only as u8);
        return Ok(mapping);
    }
    let mut previousQual = MIN_USABLE_Q_SCORE;
    for nextQual in levels {
        if nextQual < 0 {
            let text = rupicard_jdk::java::lang::double::toString(nextQual as f64);
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: qual must be >= 0.0 but got {text}\nRust source: {}:{}", file!(), line!())));
        }
        if nextQual > MAX_QUAL {
            return Err(out_of_bounds(MAX_QUAL, MAX_QUAL as usize));
        }
        let d = nextQual - previousQual;
        for q in previousQual..nextQual.min(dimension as i32) {
            let upper = !roundDown
                && match q - previousQual {
                    0 => false,
                    1 => d <= 2,
                    2 => d <= 5,
                    3 => d <= 26,
                    _ => true,
                };
            mapping[q as usize] = if upper { nextQual } else { previousQual } as u8;
        }
        previousQual = nextQual;
    }
    for q in previousQual..dimension as i32 {
        mapping[q as usize] = previousQual as u8;
    }
    Ok(mapping)
}

// RuHTSJDK's SecondaryOrSupplementarySkippingIterator consumes infallible
// records. Retain its skip policy while propagating fallible iterator errors.
fn advance(reads: &mut ReadQualityIterator<'_>) -> HtsResult<Option<ReadQualityInput>> {
    for record in reads {
        let record = record.map_err(read_failure)?;
        if !record.isSecondaryOrSupplementary() {
            return Ok(Some(record));
        }
    }
    Ok(None)
}

fn wrong_count() -> Failure {
    Failure(
        2,
        "Bad input: files do not have the same exact number of reads".into(),
    )
}

fn compare(
    first: &ReadQualityInput,
    name: &str,
    quals: &[u8],
    matrix: &mut CompareMatrix,
) -> HtsResult<()> {
    let first_name = first.getReadName().unwrap_or("null");
    if first_name != name {
        return Err(Failure(
            2,
            format!(
                "Bad input: files do not have the same exact order of reads:{first_name} vs {name}"
            ),
        ));
    }
    matrix.add(first.getBaseQualities().unwrap_or_default(), quals)
}

fn sequential(
    reader1: &mut FactorySamReader<'_>,
    input: &str,
    reference: Option<&Path>,
    stringency: Option<ValidationStringency>,
    matrix: &mut CompareMatrix,
) -> HtsResult<()> {
    let mut reader2 = open_input(input, reference, stringency)?;
    {
        let mut it1 = reader1
            .iterator()
            .map_err(read_failure)?
            .into_read_qualities();
        let mut it2 = reader2
            .iterator()
            .map_err(read_failure)?
            .into_read_qualities();
        loop {
            match (advance(&mut it1)?, advance(&mut it2)?) {
                (None, None) => break,
                (Some(r1), Some(r2)) => compare(
                    &r1,
                    r2.getReadName().unwrap_or("null"),
                    r2.getBaseQualities().unwrap_or_default(),
                    matrix,
                )?,
                _ => return Err(wrong_count()),
            }
        }
    }
    reader1.close().map_err(read_failure)?;
    reader2.close().map_err(read_failure)
}

// Only the second input crosses threads. The bounded hand-off contains
// name/quality slices in encounter order. The main thread alone updates the
// matrix and consumes errors, in the original order read1, read2, compare.
struct Batch {
    names: String,
    quals: Vec<u8>,
    ends: Vec<(usize, usize)>,
}

impl Batch {
    fn next(it: &mut ReadQualityIterator<'_>) -> (Self, HtsResult<bool>) {
        const LIMIT: usize = 128;
        let mut batch = Self {
            names: String::with_capacity(32 * LIMIT),
            quals: Vec::with_capacity(150 * LIMIT),
            ends: Vec::with_capacity(LIMIT),
        };
        for _ in 0..LIMIT {
            match advance(it) {
                Ok(Some(read)) => {
                    batch.names.push_str(read.getReadName().unwrap_or("null"));
                    batch
                        .quals
                        .extend_from_slice(read.getBaseQualities().unwrap_or_default());
                    batch.ends.push((batch.names.len(), batch.quals.len()));
                }
                Ok(None) => return (batch, Ok(false)),
                Err(error) => return (batch, Err(error)),
            }
            if batch.quals.len() >= 256 * 1024 {
                break;
            }
        }
        (batch, Ok(true))
    }
}

fn parallel(
    reader1: &mut FactorySamReader<'_>,
    input: &str,
    reference: Option<&Path>,
    matrix: &mut CompareMatrix,
) -> HtsResult<()> {
    use std::sync::mpsc::sync_channel;
    std::thread::scope(|scope| {
        // A rendezvous bounds the lookahead to one batch. Closing the
        // receiver on a mismatch stops the producer without reading to EOF.
        let (opened, ready) = sync_channel(0);
        let (send, receive) = sync_channel(0);
        let worker = std::thread::Builder::new()
            .spawn_scoped(scope, move || -> HtsResult<()> {
                let mut reader2 = open_input(input, reference, Some(ValidationStringency::STRICT))?;
                if opened.send(()).is_err() {
                    return Ok(());
                }
                {
                    let mut it2 = reader2
                        .iterator()
                        .map_err(read_failure)?
                        .into_read_qualities();
                    loop {
                        let (batch, status) = Batch::next(&mut it2);
                        let more = matches!(status, Ok(true));
                        if send.send((batch, status)).is_err() {
                            return Ok(());
                        }
                        if !more {
                            break;
                        }
                    }
                }
                reader2.close().map_err(read_failure)
            })
            .map_err(bad_record)?;
        let mut consume = || -> HtsResult<()> {
            // A disconnected producer returns the original reader failure on join.
            if ready.recv().is_err() {
                return Ok(());
            }
            let mut it1 = reader1
                .iterator()
                .map_err(read_failure)?
                .into_read_qualities();
            let mut current = advance(&mut it1)?;
            while let Ok((batch, status)) = receive.recv() {
                let (mut n, mut q) = (0, 0);
                for (end_name, end_qual) in batch.ends {
                    let first = current.as_ref().ok_or_else(wrong_count)?;
                    compare(
                        first,
                        &batch.names[n..end_name],
                        &batch.quals[q..end_qual],
                        matrix,
                    )?;
                    current = advance(&mut it1)?;
                    (n, q) = (end_name, end_qual);
                }
                if !status? {
                    if current.is_some() {
                        return Err(wrong_count());
                    }
                    break;
                }
            }
            Ok(())
        };
        let result = consume();
        drop(receive);
        let closed = worker
            .join()
            .map_err(|_| bad_record("Second BAM reader panicked"))?;
        result?;
        reader1.close().map_err(read_failure)?;
        closed
    })
}

fn instanceMain(samFiles: &[&str], args: &ParsedArguments<'_>) -> HtsResult<i32> {
    let mut staticQuantizationQuals = Vec::new();
    for value in args.values("static-quantized-quals") {
        if value == "null" {
            staticQuantizationQuals.clear();
        } else {
            staticQuantizationQuals.push(picard::parseInteger("static-quantized-quals", value)?);
        }
    }
    let common = PicardCommandLineProgram::parseArgs(args)?;
    if samFiles.len() != 2 {
        // Main.mainEntry prints the ordinary usage page before the command-line error.
        const USAGE: &str = include_str!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/src/main/resources/org/broadinstitute/hellbender/tools/validation/CompareBaseQualities.usage.txt"
        ));
        eprintln!("{USAGE}");
        let message = if samFiles.len() < 2 {
            "Argument Positional Argument was missing: At least 2 positional arguments must be specified."
        } else {
            "No more than 2 positional arguments may be specified."
        };
        return Err(message.into());
    }
    common.instanceMain(|common| {
        doWork(samFiles, args, common, staticQuantizationQuals)
    })
}

fn doWork(
    samFiles: &[&str],
    args: &ParsedArguments<'_>,
    common: PicardCommandLineProgram<'_>,
    staticQuantizationQuals: Vec<i32>,
) -> HtsResult<i32> {
    let roundDown = args.get("round-down-quantized") == Some("true");
    let stringency = common.VALIDATION_STRINGENCY;
    if roundDown && staticQuantizationQuals.is_empty() {
        return Err("Argument round-down-quantized has a bad value: true. This option can only be used if static-quantized-quals is also used.".into());
    }
    let staticQuantizedMapping =
        constructStaticQuantizedMapping(staticQuantizationQuals, roundDown)?;
    for &file in samFiles {
        let source = HtsPath::new(file).map_err(bad_record)?;
        let path = source.toPath().map_err(bad_record)?;
        IOUtil::assertFileIsReadable(path).map_err(|e| {
            Failure(
                3,
                format!(
                    "{}: {}\nRust source: {}:{}",
                    e.className(),
                    e.getMessage(),
                    file!(),
                    line!()
                ),
            )
        })?;
    }
    let reference = common.REFERENCE_SEQUENCE;
    let mut reader1 = open_input(samFiles[0], reference, stringency)?;
    let mut finalMatrix = CompareMatrix::new(&staticQuantizedMapping);
    let parallel_bams = stringency == Some(ValidationStringency::STRICT)
        && std::thread::available_parallelism().is_ok_and(|n| n.get() > 1)
        && samFiles.iter().all(|file| {
            Path::new(file)
                .extension()
                .is_some_and(|ext| ext.eq_ignore_ascii_case("bam"))
                && std::fs::metadata(file).is_ok_and(|m| m.is_file() && m.len() > 1_048_576)
        });
    if parallel_bams {
        parallel(&mut reader1, samFiles[1], reference, &mut finalMatrix)?;
    } else {
        sequential(
            &mut reader1,
            samFiles[1],
            reference,
            stringency,
            &mut finalMatrix,
        )?;
    }
    finalMatrix.printOutResults(args.get("output").filter(|&s| s != "null"))?;
    let different = finalMatrix.hasNonDiagonalElements();
    if args.get("throw-on-diff") == Some("true") && different {
        return Err(Failure(
            2,
            "Quality scores from the two BAMs do not match".into(),
        ));
    }
    Ok(i32::from(different))
}

pub fn run_cli_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    match parse(args).and_then(|(files, parsed)| instanceMain(&files, &parsed)) {
        Ok(result) => {
            // GATK Main prints the return value, and exits successfully for both.
            println!("Tool returned:\n{result}");
            ExitCode::SUCCESS
        }
        Err(error) => {
            if matches!(error.0, 1 | 2) {
                crate::main_program::handleUserException(&error.1);
            } else {
                eprintln!("{error}");
            }
            ExitCode::from(error.0)
        }
    }
}
