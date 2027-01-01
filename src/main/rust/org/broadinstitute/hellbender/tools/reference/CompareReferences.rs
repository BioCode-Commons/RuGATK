//! CompareReferences from GATK 4.7.0.0 for indexed references.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_exception::GATKException,
    gatk_path::{argumentFailure, inputPathFailure, GATKPath},
    logging_utils::{bindVerbosity, warnEnabled, withBoundVerbosity},
    queryname_sam::{exception, scalarGATKPath, withCheckedTempPath, withParsedArguments},
    read_walker_native::sam::ReadToolOptions,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::ReadIntervalOptions,
    reference_pair::{ReferencePair, Status},
    reference_sequence_table::{
        Dictionaries, MD5CalculationMode, Reference, ReferenceSequenceTable, TableRow,
    },
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory as Fasta},
    samtools::util::LogLevel,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    fs::File,
    io::{self, BufWriter, Write},
    process::ExitCode,
};

const RULE: &str = "*********************************************************";
#[derive(Clone, Copy, PartialEq, Eq)]
enum BaseComparisonMode {
    NO_BASE_COMPARISON,
    FULL_ALIGNMENT,
    FIND_SNPS_ONLY,
}

struct CompareReferences {
    table: ReferenceSequenceTable,
    output: Option<HtsPath>,
    displaySequencesByName: bool,
    onlyDisplayDifferingSequences: bool,
    baseComparisonMode: BaseComparisonMode,
    baseComparisonOutputDirectory: Option<HtsPath>,
    warn: bool,
    tmp: PathBuf,
    index: bool,
    digest: bool,
}

pub(crate) fn comparisonReferences<'a>(args: &'a ParsedArguments<'_>) -> HtsResult<Vec<GATKPath<'a>>> {
    GATKPath::fromCollectionArguments(
        args, "references-to-compare", Some("refcomp/references-to-compare"),
    )
}

// Both experimental reference commands finish argument conversion before
// applying the log level. A cleared level fails before checking --tmp-dir.
pub(crate) fn withReferenceStartup(
    args: &ParsedArguments<'_>,
    tool: &str,
    verbosity: Option<LogLevel>,
    temp: Option<&HtsPath>,
    execute: impl FnOnce(Option<&Path>) -> HtsResult<()>,
) -> HtsResult<()> {
    withBoundVerbosity(verbosity, || {
        let warn = warnEnabled();
        let temp = crate::command_line_program_native::checkedBoundTempPath(temp, warn.then_some(tool))?;
        withCheckedTempPath(args, crate::gkl_bgzf::Level::Writer, temp.as_deref(), |tmp| {
            if warn {
                use crate::tool_status::{warnOnToolStatus, ToolStatus};
                warnOnToolStatus(tool, ToolStatus::Experimental);
            }
            execute(tmp)
        })
    })
}

struct ReferenceArguments<'a> {
    primary: Option<GATKPath<'a>>,
    additional: Vec<GATKPath<'a>>,
    output: Option<HtsPath>,
    directory: Option<HtsPath>,
    mode: Option<MD5CalculationMode>,
    intervals: ReadIntervalOptions,
    seconds: f64,
    retries: i32,
    baseComparisonMode: BaseComparisonMode,
}

impl<'a> ReferenceArguments<'a> {
    fn bind(args: &'a ParsedArguments<'_>) -> HtsResult<(Self, Option<LogLevel>, Option<HtsPath>)> {
        // Bind in the command parser's option order. Finish argument
        // conversion before required checks and filesystem access.
        let verbosity = bindVerbosity(args.get("verbosity"))?;
        ReadToolOptions::validate_shard_limit(args)?;
        let intervals = ReadIntervalOptions::bind_set(args)?;
        let additional = comparisonReferences(args)?;
        let seconds = ReadToolOptions::parse_seconds(args)?;
        let intervals = intervals.bind_merge(args)?;
        let primary = GATKPath::fromArguments(args, "reference")?;
        let retries = crate::read_walker_native::bindReadRetries(args)?;
        let intervals = intervals.bind_exclusion(args)?.bind_padding(args)?;
        let destination = |name| {
            scalarGATKPath(args, name)
                .map(|raw| HtsPath::new(raw).map_err(|_| argumentFailure(name, raw)))
                .transpose()
        };
        let output = destination("output")?;
        let mode = if args.get("md5-calculation-mode") == Some("null") {
            None
        } else {
            Some(Self::md5_mode(args)?)
        };
        let temp = destination("tmp-dir")?;
        let directory = destination("base-comparison-output")?;
        let baseComparisonMode = Self::base_mode(args)?;
        let paths = Self {
            primary, additional, output, directory, mode, baseComparisonMode,
            intervals, seconds, retries,
        };
        Ok((paths, verbosity, temp))
    }
}

fn enum_error(key: &str, raw: &str, name: &str, allowed: &str) -> Failure {
    Failure(1, format!("Argument {key} has a bad value: {raw}. '{raw}' is not a valid value for {name}. Allowed values are Possible values: {{{allowed}}} "))
}

#[cold]
fn write_error(name: &str, path: Option<&Path>, error: io::Error) -> Failure {
    // CouldNotCreateOutputFile keeps the original GATKPath text. The NIO
    // exception uses the resolved Path and may have no separate reason.
    let detail = match (path, error.kind()) {
        (Some(path), io::ErrorKind::NotFound | io::ErrorKind::PermissionDenied) => path.display().to_string(),
        _ => {
            let message = error.to_string();
            let cause = message.split(" (os error ").next().unwrap_or(&message);
            match path {
                Some(path) => format!("{}: {cause}", path.display()),
                None => format!("{name}: {cause}"),
            }
        }
    };
    user(format!("Couldn't write file {name} because Failed to write output table. with exception {detail}"))
}
#[track_caller]
fn io_error(error: io::Error) -> Failure {
    use ruhtsjdk::htsjdk::samtools::util::RuntimeIOException;
    if error
        .get_ref()
        .is_some_and(|cause| cause.is::<RuntimeIOException>())
    {
        exception("htsjdk.samtools.util.RuntimeIOException", error)
    } else {
        exception("java.io.IOException", error)
    }
}

pub(crate) fn column(out: &mut impl Write, value: &str) -> io::Result<()> {
    if !value.contains(['\t', '\n', '\r', '"', '\\']) {
        return out.write_all(value.as_bytes());
    }
    out.write_all(b"\"")?;
    for byte in value.bytes() {
        if matches!(byte, b'"' | b'\\') {
            out.write_all(b"\\")?;
        }
        out.write_all(&[byte])?;
    }
    out.write_all(b"\"")
}

impl ReferenceArguments<'_> {
    fn md5_mode(args: &ParsedArguments<'_>) -> HtsResult<MD5CalculationMode> {
        Ok(match args
            .get("md5-calculation-mode")
            .unwrap_or("RECALCULATE_IF_MISSING")
        {
            "USE_DICT" => MD5CalculationMode::USE_DICT,
            "RECALCULATE_IF_MISSING" => MD5CalculationMode::RECALCULATE_IF_MISSING,
            "ALWAYS_RECALCULATE" => MD5CalculationMode::ALWAYS_RECALCULATE,
            raw => {
                return Err(enum_error(
                    "md5-calculation-mode",
                    raw,
                    "MD5CalculationMode",
                    "USE_DICT, RECALCULATE_IF_MISSING, ALWAYS_RECALCULATE",
                ))
            }
        })
    }

    fn base_mode(args: &ParsedArguments<'_>) -> HtsResult<BaseComparisonMode> {
        Ok(match args.get("base-comparison").unwrap_or("NO_BASE_COMPARISON") {
            "NO_BASE_COMPARISON" => BaseComparisonMode::NO_BASE_COMPARISON,
            "FIND_SNPS_ONLY" => BaseComparisonMode::FIND_SNPS_ONLY,
            "FULL_ALIGNMENT" => BaseComparisonMode::FULL_ALIGNMENT,
            raw => {
                return Err(enum_error(
                    "base-comparison",
                    raw,
                    "BaseComparisonMode",
                    "NO_BASE_COMPARISON, FULL_ALIGNMENT, FIND_SNPS_ONLY",
                ))
            }
        })
    }
}

impl CompareReferences {
    fn onTraversalStart(
        args: &ParsedArguments<'_>, tmp: Option<&Path>, paths: ReferenceArguments<'_>,
    ) -> HtsResult<Self> {
        crate::command_line_program_native::validateGcsMaxRetries(paths.retries)?;
        let baseComparisonMode = paths.baseComparisonMode;
        // directlyAccessEngineReferenceDataSource rejects an explicitly
        // cleared primary reference before opening any additional paths.
        let reference = paths.primary
            .ok_or_else(|| GATKException::new("Attempted to retrieve null reference!"))?;
        let mut intervals = Some(paths.intervals);
        let mut dictionaries = Dictionaries::new();
        let mut keys = Vec::with_capacity(1 + paths.additional.len());
        for source in std::iter::once(reference).chain(paths.additional) {
            let path = source.asHtsPath().toPath().map_err(inputPathFailure)?.to_path_buf();
            let ctx = ReferenceContext::new(&path)?;
            let dict = ctx.getSequenceDictionary()?.clone();
            ctx.close()?;
            // GATKTool resolves intervals against the primary dictionary.
            // CompareReferences still compares complete dictionaries.
            if let Some(bound) = intervals.take() {
                if args.has("intervals") || args.has("exclude-intervals") {
                    bound.resolve(args, &dict)?;
                }
                crate::progress_meter::ProgressMeter::validateSeconds(paths.seconds)?;
            }
            // LinkedHashMap uses the GATKPath key, including its tag and
            // unordered attributes. Replacing a key preserves its position.
            if let Some(i) = keys.iter().position(|key| key == &source) {
                dictionaries[i].1 = dict;
                continue;
            }
            keys.push(source);
            let name = path
                .file_name()
                .and_then(OsStr::to_str)
                .ok_or("Missing reference filename")?
                .to_owned();
            dictionaries.push((Reference { path, name }, dict));
        }
        let mut directory = None;
        if baseComparisonMode != BaseComparisonMode::NO_BASE_COMPARISON {
            let path = paths.directory.ok_or_else(|| exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"org.broadinstitute.hellbender.engine.GATKPath.getRawInputString()\" because \"file\" is null"
            ))?;
            if !path.toPath().map_err(inputPathFailure)?.exists() {
                let raw = path.getRawInputString();
                return Err(user(format!(
                    "Couldn't write file {raw} because Output directory non-existent."
                )));
            }
            if dictionaries.len() != 2 {
                return Err(user(
                    "Bad input: Base comparison modes can only be run on 2 references.",
                ));
            }
            directory = Some(path);
        }
        // An explicitly cleared enum first fails when the table needs its MD5 mode.
        let mode = paths.mode.ok_or_else(|| exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "org.broadinstitute.hellbender.tools.reference.CompareReferences$MD5CalculationMode.ordinal()" because "this.md5Mode" is null"#,
        ))?;
        Ok(Self {
            table: ReferenceSequenceTable::new(dictionaries, mode),
            output: paths.output,
            displaySequencesByName: args.get("display-sequences-by-name") == Some("true"),
            onlyDisplayDifferingSequences: args.get("display-only-differing-sequences")
                == Some("true"),
            baseComparisonMode,
            baseComparisonOutputDirectory: directory,
            tmp: tmp.map_or_else(std::env::temp_dir, Path::to_path_buf),
            index: args.get("create-output-variant-index") != Some("false"),
            digest: args.get("create-output-variant-md5") == Some("true"),
            warn: !matches!(args.get("verbosity"), Some("ERROR")),
        })
    }

    fn writeTable(&self, out: impl Write, name: &str) -> HtsResult<()> {
        let mut writer = BufWriter::new(out);
        let header = self.table.getColumnNames();
        let rows = self.table.iterator()?;
        let write = || -> io::Result<()> {
            for (i, value) in header.iter().enumerate() {
                if i != 0 {
                    writer.write_all(b"\t")?;
                }
                column(&mut writer, value)?;
            }
            writer.write_all(b"\n")?;
            for row in rows {
                for (i, value) in row.getEntries().iter().enumerate() {
                    if i != 0 {
                        writer.write_all(b"\t")?;
                    }
                    let value = value.as_ref().expect("initialized reference column");
                    column(&mut writer, value.getColumnValue())?;
                }
                writer.write_all(b"\n")?;
            }
            writer.flush()
        };
        write().map_err(|e| write_error(name, None, e))
    }

    fn writeTableBySequenceName(&self, out: &mut impl Write) -> HtsResult<()> {
        writeln!(out, "{RULE}\nName \tMD5 \tReference").map_err(io_error)?;
        for name in self.table.getAllSequenceNames()? {
            let rows = self.table.queryBySequenceName(name)?;
            if self.onlyDisplayDifferingSequences
                && self.table.queryBySequenceName(name)?.nth(1).is_none()
            {
                continue;
            }
            self.displayBySequenceName(rows, name, out)
                .map_err(io_error)?;
        }
        Ok(())
    }

    fn displayBySequenceName<'a>(
        &self,
        rows: impl Iterator<Item = &'a TableRow>,
        name: &str,
        out: &mut impl Write,
    ) -> io::Result<()> {
        write!(out, "{name}")?;
        for row in rows {
            write!(out, "\n\t{}\t", row.getMd5())?;
            for entry in row.getEntries().iter().skip(2).flatten() {
                if entry.getColumnValue() == name {
                    write!(out, "{}\t", entry.getColumnName())?;
                }
            }
        }
        writeln!(out)
    }

    fn runFindSNPS(&self, pair: &ReferencePair) -> HtsResult<()> {
        let (left, right) = (pair.getRef1(), pair.getRef2());
        let location = self
            .baseComparisonOutputDirectory
            .as_ref()
            .expect("validated directory");
        let file = location
            .toPath()
            .map_err(user)?
            .join(format!("{}_{}_snps.tsv", left.name, right.name));
        // CouldNotCreateOutputFile receives directory + "/" + snpsOutput,
        // where snpsOutput already contains the directory component.
        let write = |e: io::Error| {
            let message = e.to_string();
            let cause = message.split(" (os error ").next().unwrap_or(&message);
            user(format!("Couldn't write file {}/{} because Failed to write output table. with exception {}: {cause}",
                location.getRawInputString(), file.display(), file.display()))
        };
        let mut out = BufWriter::new(File::create(&file).map_err(write)?);
        let mut a =
            Fasta::getReferenceSequenceFile(&left.path).map_err(|e| Failure(3, e.toString()))?;
        let mut b =
            Fasta::getReferenceSequenceFile(&right.path).map_err(|e| Failure(3, e.toString()))?;
        write!(out, "Sequence Name\tPosition\t").map_err(write)?;
        column(&mut out, &left.name).map_err(write)?;
        out.write_all(b"\t").map_err(write)?;
        column(&mut out, &right.name).map_err(write)?;
        out.write_all(b"\n").map_err(write)?;
        for name in self.table.getAllSequenceNames()? {
            let mut rows = self.table.queryBySequenceName(name)?;
            let (Some(first), Some(second), None) = (rows.next(), rows.next(), rows.next()) else {
                continue;
            };
            if first.getLength() != second.getLength() {
                if self.warn {
                    eprintln!("WARN  CompareReferences - Lengths for sequence {name} are not equal and can't be compared. Consider running in FULL_ALIGNMENT mode.");
                }
                continue;
            }
            let length = i64::from(first.getLength());
            let mut start = 1_i64;
            while start <= length {
                let end = length.min(start + (1 << 20) - 1);
                let read = |reader: &mut dyn ReferenceSequenceFile| {
                    reader
                        .getSubsequenceAt(name, start, end)
                        .map_err(|e| Failure(3, e.toString()))?
                        .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
                };
                let x = read(a.as_mut())?;
                let y = read(b.as_mut())?;
                if x.length() != y.length() || i64::from(x.length()) != end - start + 1 {
                    return Err(exception(
                        "java.lang.IllegalStateException",
                        "incomplete reference interval",
                    ));
                }
                for (pos, (&u, &v)) in x.getBases().iter().zip(y.getBases()).enumerate() {
                    if u != v {
                        column(&mut out, name).map_err(write)?;
                        writeln!(
                            out,
                            "\t{}\t{}\t{}",
                            start + pos as i64,
                            char::from(u),
                            char::from(v)
                        )
                        .map_err(write)?;
                    }
                }
                start = end + 1;
            }
        }
        b.close().map_err(io_error)?;
        a.close().map_err(io_error)?;
        out.flush().map_err(write)
    }

    fn traverse(mut self) -> HtsResult<()> {
        self.table.build(self.warn)?;
        // TableColumnCollection.checkNames runs before the target is opened.
        if self.table.getColumnIndices().len() != self.table.getColumnNames().len() {
            let mut seen = std::collections::HashSet::new();
            for name in self.table.getColumnNames() {
                if !seen.insert(name) {
                    return Err(exception(
                        "java.lang.IllegalArgumentException",
                        format!("more than one column have the same name: {name}"),
                    ));
                }
            }
        }
        let mut stdout = io::stdout().lock();
        if let Some(output) = &self.output {
            let name = output.getRawInputString();
            // Only stream creation failures reach the table writer's
            // IOException handler. URI conversion fails before it opens.
            let path = output.toPath().map_err(inputPathFailure)?;
            let file = File::create(path).map_err(|e| write_error(name, Some(path), e))?;
            self.writeTable(file, name)?;
        } else {
            // TableWriter closes System.out here. Analysis still runs, but subsequent reports are suppressed.
            self.writeTable(&mut stdout, "System.out")?;
        }
        if self.output.is_some() && self.displaySequencesByName {
            self.writeTableBySequenceName(&mut stdout)?;
        }
        let pairs = self.table.compareAllReferences()?;
        if self.output.is_some() {
            writeln!(stdout, "{RULE}").map_err(io_error)?;
            for pair in &pairs {
                writeln!(stdout, "{pair}").map_err(io_error)?;
            }
        }
        drop(stdout);
        let first = pairs.first().ok_or_else(|| {
            exception(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        if first.getAnalysis().contains(&Status::DIFFER_IN_SEQUENCE) {
            match self.baseComparisonMode {
                BaseComparisonMode::FIND_SNPS_ONLY => self.runFindSNPS(first)?,
                BaseComparisonMode::FULL_ALIGNMENT => self.runFullAlignment(first)?,
                BaseComparisonMode::NO_BASE_COMPARISON => {}
            }
        }
        Ok(())
    }
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    let mut fields = vec![
        Spec::new("help", "h", true, true),
        Spec::new("reference", "R", false, false).taggable(),
        Spec::new("references-to-compare", "refcomp", false, true).taggable(),
        Spec::new("output", "O", false, false).taggable(),
        Spec::new("md5-calculation-mode", "md5-calculation-mode", false, false),
        Spec::new("display-sequences-by-name", "", true, false),
        Spec::new("display-only-differing-sequences", "", true, false),
        Spec::new("base-comparison", "", false, false),
        Spec::new("base-comparison-output", "", false, false).taggable(),
        crate::optional_interval_argument_collection::OptionalIntervalArgumentCollection::INTERVALS,
        Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
        Spec::new("interval-set-rule", "isr", false, false),
        Spec::new("interval-merging-rule", "imr", false, false),
        Spec::new("interval-padding", "ip", false, false),
        Spec::new("interval-exclusion-padding", "ixp", false, false),
        Spec::new("disable-sequence-dictionary-validation", "disable-sequence-dictionary-validation", true, false),
        Spec::new("disable-bam-index-caching", "DBIC", true, false),
        Spec::new("add-output-sam-program-record", "add-output-sam-program-record", true, false),
        Spec::new("add-output-vcf-command-line", "add-output-vcf-command-line", true, false),
        Spec::new("tmp-dir", "", false, false).taggable(),
        Spec::new("QUIET", "", true, false),
        Spec::new("verbosity", "verbosity", false, false),
    ];
    ReadToolOptions::extend_inherited(&mut fields);
    fields.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
    let usage = crate::main_program::ToolUsage::CompareReferences;
    crate::variant_walker::native::report(withParsedArguments(args, &fields, Some(usage), |args| {
        let (paths, verbosity, temp) = ReferenceArguments::bind(args)
            .inspect_err(|_| usage.print_parse_error_usage())?;
        // Required checks and interval resolution run after plugin selection.
        if paths.additional.is_empty() || !args.has("reference") {
            let name = if paths.additional.is_empty() { "references-to-compare" } else { "reference" };
            let error = Failure(1, format!("Argument {name} was missing: Argument '{name}' is required"));
            usage.print_read_interval_error_usage(args, &error);
            return Err(error);
        }
        withReferenceStartup(args, "CompareReferences", verbosity, temp.as_ref(), |tmp| {
            CompareReferences::onTraversalStart(args, tmp, paths)
                .inspect_err(|error| usage.print_read_interval_error_usage(args, error))?
                .traverse()
        })
    }))
}

use crate::mummer_executor::{MummerExecutor, Workspace};
use ruhtsjdk::htsjdk::{
    samtools::{reference::FastaReferenceWriterBuilder, SAMSequenceDictionary},
    variant::{
        variantcontext::{
            writer::{Options, VariantContextWriter, VariantContextWriterBuilder},
            Allele, VariantContext, VariantContextBuilder,
        },
        vcf::VCFHeader,
    },
};
use std::{
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
};

fn variant_error(error: impl std::fmt::Display) -> Failure {
    exception("java.lang.IllegalArgumentException", error)
}

struct MummerIndel {
    chr: String,
    pos: i32,
    reference: Vec<u8>,
    alt: Vec<u8>,
    isInsertion: bool,
}
impl MummerIndel {
    fn getAsVCFRecord(&self) -> HtsResult<VariantContext> {
        let pos = i64::from(self.pos);
        let stop = if self.isInsertion {
            pos
        } else {
            pos + self.reference.len() as i64 - 1
        };
        VariantContextBuilder::new()
            .chr(self.chr.as_str())
            .start(pos)
            .stop(stop)
            .alleles(vec![
                Allele::create(&self.reference, true).map_err(variant_error)?,
                Allele::create(&self.alt, false).map_err(variant_error)?,
            ])
            .make()
            .map_err(variant_error)
    }
}

impl CompareReferences {
    fn generateFastaForSequence(path: &Path, name: &str, output: &Path) -> HtsResult<()> {
        let mut reader = Fasta::getReferenceSequenceFile(path).map_err(variant_error)?;
        let length = reader
            .getSequenceDictionary()
            .and_then(|d| d.getSequence(name))
            .ok_or_else(|| {
                exception(
                    "java.lang.NullPointerException",
                    "Missing reference sequence",
                )
            })?
            .getSequenceLength();
        let mut writer = FastaReferenceWriterBuilder::new()
            .setFastaFile(output)
            .setBasesPerLine(80)
            .build()
            .map_err(variant_error)?;
        let seq = reader
            .getSubsequenceAt(name, 1, i64::from(length))
            .map_err(variant_error)?
            .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
        writer.addSequence(&seq).map_err(variant_error)?;
        writer.close().map_err(variant_error)?;
        reader.close().map_err(io_error)
    }
    fn runFullAlignment(&self, pair: &ReferencePair) -> HtsResult<()> {
        let workspace = Workspace::create(&self.tmp)?;
        let mut files = Vec::new();
        let mut executor = None;
        for name in self.table.getAllSequenceNames()? {
            if self.table.queryBySequenceName(name)?.count() != 2 {
                continue;
            }
            let directory = workspace.0.join(files.len().to_string());
            std::fs::create_dir(&directory).map_err(io_error)?;
            let first = directory.join("reference.fasta");
            let second = directory.join("comparison.fasta");
            Self::generateFastaForSequence(&pair.getRef1().path, name, &first)?;
            Self::generateFastaForSequence(&pair.getRef2().path, name, &second)?;
            if executor.is_none() {
                executor = Some(MummerExecutor::new()?);
            }
            files.push(
                executor
                    .as_ref()
                    .expect("MUMmer initialized")
                    .executeMummer(&first, &second, &directory)?,
            );
        }
        let merged = workspace.0.join("merged.snps");
        Self::mergeSnpsFiles(&files, &merged)?;
        self.convertSnpsFileToVCF(pair, &merged)
    }
    fn mergeSnpsFiles(files: &[PathBuf], merged: &Path) -> HtsResult<()> {
        let mut out = BufWriter::new(File::create(merged).map_err(io_error)?);
        for file in files {
            let reader = BufReader::new(File::open(file).map_err(io_error)?);
            for line in reader.lines() {
                let line = line.map_err(io_error)?;
                writeln!(out, "{}", line.trim()).map_err(io_error)?;
            }
        }
        out.flush().map_err(io_error)
    }
    fn createVCFWriter(
        &self,
        file: &Path,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .clearOptions()
            .setOutputPath(file)
            .map_err(io_error)?;
        if self.index {
            builder
                .setReferenceDictionary(Some(dictionary.clone()))
                .setOption(Options::INDEX_ON_THE_FLY);
        }
        builder.setCreateMD5(self.digest);
        let mut writer = builder.build().map_err(io_error)?;
        let mut header = VCFHeader::new();
        header
            .setSequenceDictionary(dictionary)
            .map_err(variant_error)?;
        writer.writeHeader(&header).map_err(io_error)?;
        Ok(writer)
    }
    fn convertSnpsFileToVCF(&self, pair: &ReferencePair, merged: &Path) -> HtsResult<()> {
        let dir = self
            .baseComparisonOutputDirectory
            .as_ref()
            .expect("validated directory");
        let vcf = dir.toPath().map_err(user)?.join(format!(
            "{}_{}.vcf",
            pair.getRef1AsString(),
            pair.getRef2AsString()
        ));
        let mut source = ReferenceContext::new(&pair.getRef1().path)?;
        let mut writer = self.createVCFWriter(&vcf, source.getSequenceDictionary()?)?;
        let input = BufReader::new(File::open(merged).map_err(io_error)?);
        let mut currentIndel: Option<MummerIndel> = None;
        let mut previousPos = -1_i32;
        for line in input.lines() {
            let row = line.map_err(io_error)?;
            let mut fields = row.split('\t');
            let pos = fields
                .next()
                .unwrap_or_default()
                .parse::<i32>()
                .map_err(|_| user("Expected integer position, but found non-integer value."))?;
            let reference = fields.next().unwrap_or_default().as_bytes();
            let alternate = fields.next().unwrap_or_default().as_bytes();
            let contig = fields
                .nth(9)
                .ok_or_else(|| user("Error converting snps file to VCF."))?;
            let insertion = reference == b"." && alternate != b".";
            let deletion = reference != b"." && alternate == b".";
            if let Some(indel) = currentIndel.as_mut() {
                if insertion && indel.isInsertion && pos == previousPos {
                    indel.alt.extend_from_slice(alternate);
                    continue;
                }
                if deletion && !indel.isInsertion && pos == previousPos.wrapping_add(1) {
                    indel.reference.extend_from_slice(reference);
                    previousPos = pos;
                    continue;
                }
                writer.add(indel.getAsVCFRecord()?).map_err(io_error)?;
                currentIndel = None;
            }
            if insertion || deletion {
                let paddedPos = pos.wrapping_sub(1);
                let base = source.getBase(contig, paddedPos)?;
                let mut indel = MummerIndel {
                    chr: contig.to_owned(),
                    pos: paddedPos,
                    reference: vec![base],
                    alt: vec![base],
                    isInsertion: insertion,
                };
                if insertion {
                    indel.alt.extend_from_slice(alternate);
                } else {
                    indel.reference.extend_from_slice(reference);
                }
                currentIndel = Some(indel);
            } else {
                let variant = VariantContextBuilder::new()
                    .chr(contig)
                    .start(i64::from(pos))
                    .stop(i64::from(pos))
                    .alleles(vec![
                        Allele::create(reference, true).map_err(variant_error)?,
                        Allele::create(alternate, false).map_err(variant_error)?,
                    ])
                    .make()
                    .map_err(variant_error)?;
                writer.add(variant).map_err(io_error)?;
            }
            previousPos = pos;
        }
        if let Some(indel) = currentIndel {
            writer.add(indel.getAsVCFRecord()?).map_err(io_error)?;
        }
        source.close()?;
        writer.close().map_err(io_error)
    }
}
