//! VariantsToTable over the local VariantWalkerBase and RuHTSJDK.
#![allow(non_snake_case)]
use crate::{
    base_utils::isTransition,
    command_line_program_native::{checkedBoundTempPath, warnEnabled},
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    interval_filtering_vcf_writer_native::Mode,
    logging_utils::{bindVerbosity, infoEnabled, withBoundVerbosity, LoggingUtils},
    progress_meter::ProgressMeter,
    queryname_sam::{exception, withCheckedTempPath, withParsedArguments},
    read_input_argument_collection::{
        bindReadValidationStringency, BoundReadPaths, READ_INDEX, READ_VALIDATION_STRINGENCY,
    },
    read_walker_native::{
        bindReadRetries, filter_options::native::{checkResolvedInstances, validateWalkerPlugins},
        library, sam::ReadToolOptions, ReadsPathDataSource, ARGS as READ_OPTIONS, SEQUENCE_DICTIONARY,
    },
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::ReadIntervalOptions,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, internal, VariantWalkerBase, OPTIONS as WALKER_OPTIONS},
};
use ruhtsjdk::htsjdk::{io::IOPath, samtools::util::LogLevel};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantAttribute as Value, VariantContext, VariantContextError},
    vcf::{VCFHeader, VCFHeaderLineCount},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::double;
use std::{
    borrow::Cow,
    ffi::OsStr,
    fmt::{Display, Write as _},
    fs::File,
    io::{BufWriter, Write},
    process::ExitCode,
    time::Instant,
};

const MISSING_DATA: &str = "NA";
const SPLIT_MULTI_ALLELIC_LONG_NAME: &str = "split-multi-allelic";
const SPLIT_MULTI_ALLELIC_SHORT_NAME: &str = "SMA";
const OPTIONS: &[Spec<'static>] = &[
    Spec::new("help", "h", true, true),
    Spec::new("output", "O", false, false),
    Spec::new("fields", "F", false, true),
    Spec::new("genotype-fields", "GF", false, true),
    Spec::new("asFieldsToTake", "ASF", false, true),
    Spec::new("asGenotypeFieldsToTake", "ASGF", false, true),
    Spec::new("show-filtered", "raw", true, false),
    Spec::new(SPLIT_MULTI_ALLELIC_LONG_NAME, SPLIT_MULTI_ALLELIC_SHORT_NAME, true, false),
    Spec::new("moltenize", "moltenize", true, false),
    Spec::new("error-if-missing-data", "EMD", true, false),
    Spec::new("variant-output-filtering", "", false, false),
    Spec::new("add-output-sam-program-record", "", true, false),
    Spec::new("disable-bam-index-caching", "DBIC", true, false),
    Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    Spec::new("disable-tool-default-read-filters", "disable-tool-default-read-filters", true, false),
    Spec::new("input", "I", false, true).taggable(),
    READ_INDEX.taggable(),
    SEQUENCE_DICTIONARY,
    READ_VALIDATION_STRINGENCY,
];

struct TableArguments<'a> {
    variant: Option<GATKPath<'a>>,
    reference: Option<GATKPath<'a>>,
    master: Option<GATKPath<'a>>,
    temp: Option<GATKPath<'a>>,
    reads: BoundReadPaths<'a>,
    verbosity: Option<LogLevel>,
    intervals: ReadIntervalOptions,
    mode: Mode,
    retries: i32,
    seconds: f64,
}

impl<'a> TableArguments<'a> {
    fn specs() -> Vec<Spec<'static>> {
        let mut options = OPTIONS.to_vec();
        // GATKTool exposes both sets of writer options to text tools. Keep
        // the full aliases on options also inherited from VariantWalkerBase.
        ReadToolOptions::extend_inherited(&mut options);
        options.extend_from_slice(ReadToolOptions::WRITER_ARGUMENTS);
        options.extend(READ_OPTIONS.iter().filter(|s| matches!(
            s.name, "read-filter" | "inverted-read-filter" | "disable-read-filter" |
                "minimum-mapping-quality" | "maximum-mapping-quality"
        )).copied());
        options.extend(library::ARGUMENTS.iter().map(|(spec, _)| *spec));
        for field in WALKER_OPTIONS {
            if !options.iter().any(|s| s.name == field.name) {
                // Keep aliases and tagging. Validate the driving input after
                // scalar conversion and the tool's own required fields.
                options.push(Spec { required: field.required && field.name != "variant", ..*field });
            }
        }
        options.iter_mut().for_each(ReadToolOptions::preserve_flag_alias);
        options
    }

    fn bind(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        // Barclay converts scalars before checking required output. A
        // cleared verbosity is legal until CommandLineProgram applies it.
        let verbosity = bindVerbosity(args.get("verbosity"))?;
        bindReadValidationStringency(args)?;
        ReadToolOptions::validate_shard_limit(args)?;
        let intervals = ReadIntervalOptions::bind_set(args)?;
        let sources = BoundReadPaths::bindOptionalInputs(args)?;
        let seconds = ReadToolOptions::parse_seconds(args)?;
        let intervals = intervals.bind_merge(args)?;
        // Construct path values in descriptor order. Do not resolve either
        // provider until startup, including when the other path is invalid.
        let reference = GATKPath::fromArguments(args, "reference")?;
        let retries = bindReadRetries(args)?;
        let variant = GATKPath::fromArguments(args, "variant")?;
        let master = GATKPath::fromArguments(args, "sequence-dictionary")?;
        let intervals = intervals.bind_exclusion(args)?.bind_padding(args)?;
        let mode = match args.get("variant-output-filtering") {
            None | Some("null") => Mode::Anywhere,
            Some(raw) => Mode::from_argument(raw)?,
        };
        // Convert the temp path and numeric filter operands before read
        // indexes. Existence and permission checks still belong to startup.
        let has_filters = library::has_header_arguments(args);
        if has_filters {
            library::bind_header_arguments(args)?;
        }
        let temp = GATKPath::fromArguments(args, "tmp-dir")?;
        let reads = BoundReadPaths::bindRemaining(args, sources)?;
        // GATKTool resolves plugin arguments before checking required
        // tool options. With no reads, makeReadFilter selects ALLOW_ALL
        // without setting a header or evaluating any of the predicates.
        if has_filters {
            validateWalkerPlugins(args, &["WellformedReadFilter"], true)?;
        }
        for name in ["output", "variant"] {
            if !args.has(name) {
                return Err(Failure(1, format!("Argument {name} was missing: Argument '{name}' is required")));
            }
        }
        Ok(Self { variant, reference, master, temp, reads, verbosity, intervals, mode, retries, seconds })
    }
}

fn warn(message: &str) {
    if warnEnabled() { eprintln!("WARN  VariantsToTable - {message}"); }
}

fn info(message: std::fmt::Arguments<'_>) {
    if infoEnabled() {
        LoggingUtils::logDuringParsing(LogLevel::INFO, "VariantsToTable", message);
    }
}

fn displayTime() -> String {
    crate::abstract_concordance_walker::getDateTimeForDisplay()
        .unwrap_or_else(|_| rupicard_jdk::java::util::date::now_string())
}

fn printStartupMessage(args: &ParsedArguments<'_>, start: &str, retries: i32) {
    const LINE: &str = "------------------------------------------------------------";
    info(format_args!("{LINE}"));
    info(format_args!("RuGATK v{} ({} {})", env!("CARGO_PKG_VERSION"),
        std::env::consts::OS, std::env::consts::ARCH));
    info(format_args!("For support and documentation go to {}", crate::help_constants::GATK_MAIN_SITE));
    // CommandLineProgram stops emitting the startup banner if the local
    // hostname cannot be resolved. The engine and footer still run.
    #[cfg(target_os = "linux")]
    if let Ok(host) = std::fs::read_to_string("/proc/sys/kernel/hostname") {
        use std::net::ToSocketAddrs;
        let host = host.trim();
        if !host.is_empty() && host != "localhost"
            && (host, 0).to_socket_addrs().ok().and_then(|mut ips| ips.next()).is_none()
        {
            return;
        }
    }
    info(format_args!("Start Date/Time: {start}"));
    info(format_args!("{LINE}"));
    info(format_args!("{LINE}"));
    info(format_args!("GCS max retries/reopens: {retries}"));
    let config = crate::config_factory_native::getGATKConfig();
    let project = match args.get("gcs-project-for-requester-pays") {
        Some("null") => None,
        Some(id) => Some(id),
        None => config.as_ref().map(|c| c.gcsProjectForRequesterPays()),
    };
    match project {
        None | Some("") => info(format_args!("Requester pays: disabled")),
        Some(id) => info(format_args!("Requester pays: enabled. Billed to: {id}")),
    }
}

fn printCompletionMessage(start: Instant) {
    // The footer goes directly to stderr at every verbosity, including
    // after a failed startup. A logging failure must not replace the result.
    let mut elapsed = format!("{:.2}", start.elapsed().as_millis() as f64 / 60_000.0);
    let mut digits = elapsed.len() - 3;
    while digits > 3 {
        digits -= 3;
        elapsed.insert(digits, ',');
    }
    let _ = writeln!(std::io::stderr().lock(),
        "[{}] org.broadinstitute.hellbender.tools.walkers.variantutils.VariantsToTable done. Elapsed time: {elapsed} minutes.",
        displayTime());
    // A native process has no Java heap. Report the kernel's actual peak
    // resident set when available, with an explicit metric and unit.
    #[cfg(target_os = "linux")]
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        if let Some(peak) = status.lines().find_map(|line| line.strip_prefix("VmHWM:")) {
            let _ = writeln!(std::io::stderr().lock(), "Peak RSS: {}", peak.trim());
        }
    }
}

fn decode(error: VariantContextError) -> crate::failure::Failure {
    exception(error.className(), &error)
}

// The default tabular mode needs only one buffer per output row. Molten
// output must retain cell boundaries until all missing fields have been checked.
struct Record {
    text: String,
    used: usize,
    cells: Option<Vec<String>>,
}

impl Record {
    fn new(molten: bool) -> Self {
        Self { text: String::new(), used: 0, cells: molten.then(Vec::new) }
    }

    fn clear(&mut self) {
        self.text.clear();
        self.used = 0;
    }

    fn next(&mut self) -> &mut String {
        let i = self.used;
        self.used += 1;
        if let Some(cells) = self.cells.as_mut() {
            // Reuse the cell buffers between sites, including after a shorter row.
            if i == cells.len() { cells.push(String::new()); }
            cells[i].clear();
            return &mut cells[i];
        }
        if i != 0 { self.text.push('\t'); }
        &mut self.text
    }
}

fn scalar(records: &mut [Record], value: impl Display) {
    for record in records {
        write!(record.next(), "{value}").unwrap();
    }
}

fn text(records: &mut [Record], value: &str) {
    for record in records {
        record.next().push_str(value);
    }
}

// FILTER and wildcard fields always form one cell, even when their
// cardinality happens to match the number of split records.
fn textList(records: &mut [Record], values: &[String]) {
    if let [value] = values {
        return text(records, value);
    }
    for record in records {
        joined(record.next(), values, |dst, value| dst.push_str(value));
    }
}

fn appendDisplay<T: Display>(s: &mut String, value: &T) {
    write!(s, "{value}").unwrap();
}

// In a sample table, AD, PL, GQ and DP commonly contain only a few
// decimal digits. Append those directly into the reused row buffer.
#[inline]
fn appendInteger(s: &mut String, &value: &i32) {
    if !(0..1000).contains(&value) {
        return appendDisplay(s, &value);
    }
    if value >= 100 { s.push(char::from(b'0' + (value / 100) as u8)); }
    if value >= 10 { s.push(char::from(b'0' + (value / 10 % 10) as u8)); }
    s.push(char::from(b'0' + (value % 10) as u8));
}

fn integer(records: &mut [Record], value: i32) {
    for record in records { appendInteger(record.next(), &value); }
}

fn joined<T>(s: &mut String, values: &[T], append: impl Fn(&mut String, &T)) {
    for (i, x) in values.iter().enumerate() {
        if i > 0 { s.push(','); }
        append(s, x);
    }
}

fn addList<T>(records: &mut [Record], values: &[T], append: impl Fn(&mut String, &T) + Copy) {
    if records.len() != 1 && records.len() == values.len() {
        for (record, value) in records.iter_mut().zip(values) {
            append(record.next(), value);
        }
    } else {
        for record in records { joined(record.next(), values, append); }
    }
}

fn prettyPrintObject(s: &mut String, value: &Value) {
    match value {
        Value::Null => {}
        Value::List(items) => {
            for (i, x) in items.iter().enumerate() {
                if i > 0 { s.push(','); }
                prettyPrintObject(s, x);
            }
        }
        Value::Alleles(a) => joined(s, a, appendDisplay),
        Value::Integer(x) => appendInteger(s, x),
        Value::Integers(a) => joined(s, a, appendInteger),
        Value::Doubles(a) => {
            for (i, v) in a.iter().enumerate() {
                if i > 0 { s.push(','); }
                s.push_str(&double::toString(*v));
            }
        }
        Value::String(v) => s.push_str(v),
        other => write!(s, "{other}").unwrap(),
    }
}

fn addFieldValue(records: &mut [Record], value: &Value) {
    if let Value::List(items) = value {
        if records.len() != 1 && records.len() == items.len() {
            addList(records, items, appendDisplay);
            return;
        }
    }
    for record in records { prettyPrintObject(record.next(), value); }
}

fn addAlleleSpecificFieldValue(
    records: &mut [Record],
    raw: &str,
    count: Option<VCFHeaderLineCount>,
    info: bool,
) -> HtsResult<()> {
    let kind = count.ok_or_else(|| {
        let line = if info { "VCFInfoHeaderLine" } else { "VCFFormatHeaderLine" };
        let method = if info { "getInfoHeaderLine" } else { "getFormatHeaderLine" };
        exception("java.lang.NullPointerException", format!(
            "Cannot invoke \"htsjdk.variant.vcf.{line}.getCountType()\" because the return value of \"htsjdk.variant.vcf.VCFHeader.{method}(String)\" is null"
        ))
    })?;
    // String.split(",") drops trailing empty fields, except that an
    // empty input itself still has one field. A missing reference field
    // must keep the subList error even if there are no rows to output.
    let mut values = raw.trim_end_matches(',');
    if kind == VCFHeaderLineCount::R {
        if values.is_empty() && !raw.is_empty() {
            return Err(exception("java.lang.IllegalArgumentException", "fromIndex(1) > toIndex(0)"));
        }
        values = values.split_once(',').map_or("", |(_, alts)| alts);
    }
    if records.len() > 1 && values.split(',').count() == records.len() {
        for (record, value) in records.iter_mut().zip(values.split(',')) {
            record.next().push_str(value);
        }
    } else {
        text(records, values);
    }
    Ok(())
}

fn handleMissingData(
    error: bool,
    field: &str,
    records: &mut [Record],
    vc: &VariantContext,
) -> HtsResult<()> {
    if error {
        return Err(user(format!("Missing field {field} in vc {} at {}",
            vc.getSource().unwrap_or("null"), vc.toString().map_err(decode)?)));
    }
    text(records, MISSING_DATA);
    Ok(())
}

fn utf16order(a: &String, b: &String) -> std::cmp::Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

fn site(
    vc: &VariantContext,
    field: &str,
    records: &mut [Record],
    split: bool,
    error: bool,
    lastQual: &mut Option<(u64, String)>,
) -> HtsResult<()> {
    let info = vc.getCommonInfo();
    match field {
        "CHROM" => text(records, vc.getContig()),
        "POS" => scalar(records, vc.getStart()),
        "REF" => {
            let reference = vc.getReference();
            match std::str::from_utf8(reference.getDisplayBases()) {
                Ok(bases) => text(records, bases),
                Err(_) => text(records, &reference.getDisplayString()),
            }
        }
        "ALT" => {
            let alleles = vc.getAlternateAlleles();
            if alleles.is_empty() && !split {
                text(records, ".");
            } else {
                addList(records, alleles, appendDisplay);
            }
        }
        "EVENTLENGTH" => {
            let mut maxLength = 0i32;
            for a in vc.getAlternateAlleles() {
                let length = a.length() - vc.getReference().length();
                if length.abs() > maxLength.abs() { maxLength = length; }
            }
            scalar(records, maxLength);
        }
        "QUAL" => {
            // Long runs of reference records have identical missing QUAL.
            // Compare bits so the JDK spelling of -0.0 survives a cache hit.
            let value = info.getPhredScaledQual();
            let bits = value.to_bits();
            if lastQual.as_ref().is_none_or(|(key, _)| *key != bits) {
                *lastQual = Some((bits, double::toString(value)));
            }
            text(records, &lastQual.as_ref().unwrap().1);
        }
        "TRANSITION" => {
            let result = if vc.isSNP() && vc.isBiallelic() {
                i32::from(isTransition(vc.getReference().getBases()[0], vc.getAlternateAlleles()[0].getBases()[0]))
            } else { -1 };
            scalar(records, result);
        }
        "FILTER" if !info.isFiltered() => text(records, "PASS"),
        "FILTER" => textList(records, vc.filtersInIterationOrder()),
        "ID" => text(records, vc.getID()),
        "HET" => scalar(records, vc.getHetCount().map_err(decode)?),
        "HOM-REF" => scalar(records, vc.getHomRefCount().map_err(decode)?),
        "HOM-VAR" => scalar(records, vc.getHomVarCount().map_err(decode)?),
        "NO-CALL" => scalar(records, vc.getNoCallCount().map_err(decode)?),
        "TYPE" => scalar(records, vc.getType()),
        "VAR" => scalar(records, vc.getHetCount().map_err(decode)? + vc.getHomVarCount().map_err(decode)?),
        "NSAMPLES" => scalar(records, vc.getNSamples()),
        "NCALLED" => scalar(records, vc.getNSamples() - vc.getNoCallCount().map_err(decode)?),
        "MULTI-ALLELIC" => scalar(records, vc.getAlternateAlleles().len() > 1),
        "SAMPLE_NAME" => {
            let sample = vc.getGenotypeByIndex(0).map_err(decode)?.ok_or_else(|| exception(
                "java.lang.NullPointerException",
                "Cannot invoke \"htsjdk.variant.variantcontext.Genotype.getSampleName()\" because the return value of \"htsjdk.variant.variantcontext.VariantContext.getGenotype(int)\" is null",
            ))?;
            text(records, sample.getSampleName().unwrap_or_default());
        }
        _ => {
            if let Some(value) = info.getAttribute(field) {
                addFieldValue(records, value);
            } else if let Some(prefix) = field.strip_suffix('*') {
                let mut values = info.getAttributes().iter()
                    .filter(|(k, _)| k.starts_with(prefix)).map(|(_, v)| v.to_string()).collect::<Vec<_>>();
                values.sort_unstable_by(utf16order);
                values.dedup();
                if values.is_empty() { text(records, MISSING_DATA); }
                else { textList(records, &values); }
            } else {
                handleMissingData(error, field, records, vc)?;
            }
        }
    }
    Ok(())
}

struct SampleColumn {
    name: String,
    offset: Option<usize>,
    display: Option<String>,
}

impl SampleColumn {
    fn label(&self) -> &str { self.display.as_deref().unwrap_or(&self.name) }
}

struct VariantsToTable {
    fieldsToTake: Vec<String>,
    asFieldsToTake: Vec<(String, Option<VCFHeaderLineCount>)>,
    genotypeFieldsToTake: Vec<String>,
    asGenotypeFieldsToTake: Vec<(String, Option<VCFHeaderLineCount>)>,
    samples: Vec<SampleColumn>,
    splitMultiAllelic: bool,
    moltenizeOutput: bool,
    errorIfMissingData: bool,
    showFiltered: bool,
    nRecords: i64,
    records: Vec<Record>,
    lastQual: Option<(u64, String)>,
}

impl VariantsToTable {
    fn onTraversalStart(
        args: &ParsedArguments<'_>,
        header: &VCFHeader,
        out: &mut impl Write,
    ) -> HtsResult<Self> {
        let mut fields = args.values("fields").to_vec();
        let mut genotype = args.values("genotype-fields").to_vec();
        let specific = args.values("asFieldsToTake").to_vec();
        let mut specificGenotype = args.values("asGenotypeFieldsToTake").to_vec();
        if fields.is_empty() && genotype.is_empty() && specific.is_empty() && specificGenotype.is_empty() {
            warn("No fields were specified. All fields declared in the VCF header will be included in the output table.");
            fields.extend(["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER"].map(str::to_owned));
            fields.extend(header.getInfoHeaderLines().into_iter().map(|l| l.getID().to_owned()));
            for line in header.getFormatHeaderLines() {
                let id = line.getID().to_owned();
                if id == "GT" { genotype.insert(0, id); } else { genotype.push(id); }
            }
        }
        let mut samples: &[String] = &[];
        if !genotype.is_empty() || !specificGenotype.is_empty() {
            samples = crate::vcf_utils_native::getSortedSampleSetForHeader(header);
            if samples.is_empty() {
                genotype.clear();
                specificGenotype.clear();
                warn("There are no samples - the genotype fields will be ignored");
                if fields.is_empty() && specific.is_empty() {
                    return Err(user("There are no samples and no fields - no output will be produced"));
                }
            }
        }
        let split = enabled(args, SPLIT_MULTI_ALLELIC_LONG_NAME, false);
        if specificGenotype.is_empty() && specific.is_empty() && !split {
            warn("Allele-specific fields will only be split if splitting multi-allelic variants is specified (`--split-multi-allelic` or `-SMA`");
        }
        let molten = enabled(args, "moltenize", false);
        let offsets = header.getSampleNameToOffset();
        let samples: Vec<_> = samples.iter().map(|name| SampleColumn {
            offset: offsets.and_then(|index| index.get(name)).and_then(|&i| usize::try_from(i).ok()),
            name: name.clone(),
            display: name.contains(' ').then(|| name.replace(' ', "_")),
        }).collect();
        if molten {
            writeln!(out, "RecordID\tSample\tVariable\tValue").map_err(internal)?;
        } else {
            let mut labels = fields.clone();
            labels.extend(specific.iter().cloned());
            for sample in &samples {
                let prefix = sample.label();
                for gf in genotype.iter().chain(&specificGenotype) {
                    labels.push(format!("{prefix}.{gf}"));
                }
            }
            writeln!(out, "{}", labels.join("\t")).map_err(internal)?;
        }
        // The header remains constant throughout this traversal. Resolve Number=A/R
        // once, preserving the original error only when a field is actually read.
        let asFieldsToTake = specific.into_iter().map(|key| {
            let count = header.getInfoHeaderLine(&key).map(|line| line.getCountType());
            (key, count)
        }).collect();
        let asGenotypeFieldsToTake = specificGenotype.into_iter().map(|key| {
            let count = header.getFormatHeaderLine(&key).map(|line| line.getCountType());
            (key, count)
        }).collect();
        Ok(Self {
            fieldsToTake: fields, asFieldsToTake,
            genotypeFieldsToTake: genotype, asGenotypeFieldsToTake, samples,
            splitMultiAllelic: split, moltenizeOutput: molten,
            errorIfMissingData: enabled(args, "error-if-missing-data", false),
            showFiltered: enabled(args, "show-filtered", false),
            nRecords: 0, records: Vec::new(), lastQual: None,
        })
    }

    fn apply(
        &mut self,
        vc: &VariantContext,
        out: &mut impl Write,
    ) -> HtsResult<()> {
        if !self.showFiltered && vc.getCommonInfo().isFiltered() {
            return Ok(());
        }
        self.nRecords = self.nRecords.wrapping_add(1);
        let n = if self.splitMultiAllelic { vc.getAlternateAlleles().len() } else { 1 };
        while self.records.len() < n {
            self.records.push(Record::new(self.moltenizeOutput));
        }
        let records = &mut self.records[..n];
        for record in records.iter_mut() { record.clear(); }
        for field in &self.fieldsToTake {
            site(vc, field, records, self.splitMultiAllelic, self.errorIfMissingData, &mut self.lastQual)?;
        }
        for (key, count) in &self.asFieldsToTake {
            if let Some(value) = vc.getCommonInfo().getAttribute(key) {
                // Preserve getAttributeAsString(key, ".") for explicit
                // nulls. Most text VCF fields need no bracket removal.
                let mut field: Cow<'_, str> = match value {
                    Value::Null => Cow::Borrowed("."),
                    Value::String(s) => Cow::Borrowed(s),
                    other => Cow::Owned(other.to_string()),
                };
                if field.contains(['[', ']']) {
                    field.to_mut().retain(|c| c != '[' && c != ']');
                }
                if self.splitMultiAllelic {
                    addAlleleSpecificFieldValue(records, &field, *count, true)?;
                } else {
                    text(records, &field);
                }
            } else {
                handleMissingData(self.errorIfMissingData, key, records, vc)?;
            }
        }
        // Resolve a lazy row only when a genotype field was requested. BCF and VCF
        // may expose different orders. Use the header offset only on a name match.
        let genotypes = if self.samples.is_empty() {
            &[][..]
        } else {
            vc.getGenotypes().getGenotypes().map_err(|e| decode(e.into()))?
        };
        for sample in &self.samples {
            let genotype = match sample.offset.and_then(|i| genotypes.get(i)) {
                Some(g) if g.getSampleName() == Some(sample.name.as_str()) => Some(g.as_ref()),
                _ => vc.getGenotype(sample.name.as_str()).map_err(decode)?.map(|g| g.as_ref()),
            };
            for field in &self.genotypeFieldsToTake {
                if genotype.is_some_and(|g| addGenotypeField(records, g, field)) {
                    continue;
                }
                handleMissingData(self.errorIfMissingData, field, records, vc)?;
            }
            for (key, count) in &self.asGenotypeFieldsToTake {
                let Some(g) = genotype.filter(|g| g.hasAnyAttribute(key)) else {
                    handleMissingData(self.errorIfMissingData, key, records, vc)?;
                    continue;
                };
                if key == "AD" {
                    let depths = g.getAD().expect("hasAD checked");
                    if self.splitMultiAllelic {
                        // Match addList: one pair per allele for equal widths.
                        // For other widths each record gets the full list of pairs.
                        let appendPair = |dst: &mut String, alt: &i32| {
                            appendInteger(dst, &depths[0]);
                            dst.push(',');
                            appendInteger(dst, alt);
                        };
                        if records.len() > 1 && depths.len() == records.len() + 1 {
                            for (r, alt) in records.iter_mut().zip(&depths[1..]) {
                                appendPair(r.next(), alt);
                            }
                        } else {
                            for record in records.iter_mut() {
                                joined(record.next(), depths.get(1..).unwrap_or_default(), appendPair);
                            }
                        }
                    } else {
                        for r in records.iter_mut() { joined(r.next(), depths, appendInteger); }
                    }
                } else if self.splitMultiAllelic {
                    let raw = g.getExtendedAttribute(key).ok_or_else(|| exception(
                        "java.lang.NullPointerException",
                        "Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getExtendedAttribute(String)\" is null"
                    ))?;
                    addAlleleSpecificFieldValue(records, &raw.to_string(), *count, false)?;
                } else {
                    let raw = g.getAnyAttribute(key).ok_or_else(|| exception(
                        "java.lang.NullPointerException",
                        "Cannot invoke \"Object.toString()\" because the return value of \"htsjdk.variant.variantcontext.Genotype.getAnyAttribute(String)\" is null"
                    ))?;
                    scalar(records, raw);
                }
            }
        }
        for record in records {
            if let Some(cells) = &record.cells {
                // Molten output reads the original columns sequentially and
                // deliberately omits labels for allele-specific fields.
                let mut cells = cells[..record.used].iter();
                for field in &self.fieldsToTake {
                    writeln!(out, "{}\tsite\t{}\t{}", self.nRecords, field, cells.next().unwrap()).map_err(internal)?;
                }
                for sample in &self.samples {
                    let label = sample.label();
                    for gf in &self.genotypeFieldsToTake {
                        writeln!(out, "{}\t{}\t{}\t{}", self.nRecords, label, gf, cells.next().unwrap()).map_err(internal)?;
                    }
                }
            } else {
                out.write_all(record.text.as_bytes()).map_err(internal)?;
                out.write_all(b"\n").map_err(internal)?;
            }
        }
        Ok(())
    }
}

// Borrow the two primary integer lists directly rather than constructing
// boxed Java-equivalent lists for each sample, each field and each alt.
fn addGenotypeField(records: &mut [Record], g: &Genotype, key: &str) -> bool {
    match key {
        "GT" if !g.isAvailable() => return false,
        "GT" => {
            // getGenotypeStringWithReferenceState(true) uses getBaseString(),
            // not display bases: a symbolic called allele has an empty string.
            let separator = if g.isPhased() {
                Genotype::PHASED_ALLELE_SEPARATOR
            } else {
                Genotype::UNPHASED_ALLELE_SEPARATOR
            };
            for record in records {
                let s = record.next();
                for (i, allele) in g.getAlleles().iter().enumerate() {
                    if i > 0 { s.push_str(separator); }
                    if allele.isNoCall() {
                        s.push('.');
                    } else if let Ok(bases) = std::str::from_utf8(allele.getBases()) {
                        s.push_str(bases);
                    } else {
                        s.push_str(&allele.getBaseString());
                    }
                }
            }
        }
        "AD" => {
            let Some(ad) = g.getAD() else { return false; };
            addList(records, ad, appendInteger);
        }
        "PL" => {
            let Some(pl) = g.getPL() else { return false; };
            addList(records, pl, appendInteger);
        }
        "GQ" if !g.hasGQ() => return false,
        "GQ" => integer(records, g.getGQ()),
        "DP" if !g.hasDP() => return false,
        "DP" => integer(records, g.getDP()),
        "FT" => match g.getFilters() {
            Some(filter) => text(records, filter),
            None => return false,
        },
        // One locked lookup instead of hasExtendedAttribute then get.
        _ => return g.withExtendedAttribute(key, |value| {
            if let Some(value) = value.filter(|v| !matches!(v, Value::Null)) {
                addFieldValue(records, value);
                true
            } else { false }
        }),
    }
    true
}

fn execute(
    args: &ParsedArguments<'_>, bound: TableArguments<'_>, temp: Option<&std::path::Path>,
) -> HtsResult<()> {
    // CommandLineProgram.runTool logs these stages even under --QUIET.
    info(format_args!("Initializing engine"));
    let mut reference = None;
    let mut reads = None;
    let mut walker = None;
    let run = (|| {
        let master = bound.master.as_ref().map(crate::reference_utils_native::loadFastaDictionaryPath).transpose()?;
        let referencePath = bound.reference.as_ref().map(|p| p.asHtsPath().toPath())
            .transpose().map_err(user)?;
        reference = referencePath.map(ReferenceContext::new).transpose()?;
        // GATKTool resolves indices only if at least one source remains
        // after Barclay collection expansion and explicit clears.
        if !bound.reads.sources.is_empty() {
            reads = Some(ReadsPathDataSource::openBound(args, referencePath, true, bound.reads)?);
        }
        let inputs = reads.as_ref().map(|source| {
            (source.getHeader().getSequenceDictionary(), source.has_cram)
        });
        let active = walker.insert(VariantWalkerBase::newForTraversal(
            args, &mut Vec::new(), bound.intervals,
            bound.variant.as_ref().map(GATKPath::asHtsPath),
            reference.as_ref(), master.as_ref(), inputs, temp,
        )?);
        writeTable(args, active, bound.mode, bound.seconds, reads.is_some())
    })();
    // Close in GATKTool.onShutdown order even if initialization or writing
    // failed. Preserve the original failure over a later close error.
    info(format_args!("Shutting down engine"));
    let closeReference = reference.map_or(Ok(()), ReferenceContext::close);
    let closeReads = reads.as_mut().map_or(Ok(()), |source| source.close());
    let closeFeatures = walker.map_or(Ok(()), VariantWalkerBase::close);
    run.and(closeReference).and(closeReads).and(closeFeatures)
}

fn writeTable(
    args: &ParsedArguments<'_>, walker: &mut VariantWalkerBase, mode: Mode, seconds: f64,
    hasReads: bool,
) -> HtsResult<()> {
    // GATKTool enforces this after initializing the inputs, even when
    // writing plain text. Only a VCF writer would filter the emitted rows.
    if mode != Mode::Anywhere && args.values("intervals").is_empty()
        && args.values("exclude-intervals").is_empty()
    {
        crate::main_program::ToolUsage::VariantsToTable.print_parse_error_usage();
        return Err(Failure(1, "Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into()));
    }
    let progress = infoEnabled();
    let mut meter = ProgressMeter::with_disabled(seconds, !progress)?;
    meter.setRecordLabel("variants")?;
    info(format_args!("Done initializing engine"));
    let path = args.get("output").expect("required output");
    // createPrintStream uses System.out for a cleared String field. Missing
    // -O is still a required-argument error, and ./null is a real file.
    let mut stdout;
    let mut file;
    let destination: &mut dyn Write = if path == "null" {
        stdout = std::io::stdout().lock();
        &mut stdout
    } else {
        // CouldNotCreateOutputFile(String, Exception) reports the path.
        file = File::create(path).map_err(|_| user(path))?;
        &mut file
    };
    let mut out = BufWriter::with_capacity(64 * 1024, destination);
    let mut tool = VariantsToTable::onTraversalStart(args, walker.getHeaderForVariants(), &mut out)?;
    meter.start()?;
    // VariantWalker constructs its read filter after onTraversalStart. The
    // table never asks the resulting reads context for any records.
    if hasReads && library::has_header_arguments(args) {
        checkResolvedInstances(args)?;
        library::initialize_header_arguments(args)?;
    }
    let status = walker.traverse(|vc| {
        tool.apply(&vc, &mut out)?;
        if progress {
            // ProgressMeter asks for coordinates only at a time check.
            meter.update(|| Ok(Some((vc.getContig().to_owned(), vc.getStart()))))?;
        }
        Ok(())
    }).and_then(|()| meter.stop());
    status.and(out.flush().map_err(internal))
}

pub(crate) fn run(args: &[String]) -> HtsResult<()> {
    if let Some(status) = crate::main_program::namedRequest("VariantsToTable", args) {
        return status;
    }
    run_tool(args)
}

fn run_tool(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let usage = crate::main_program::ToolUsage::VariantsToTable;
    let options = TableArguments::specs();
    withParsedArguments(args, &options, Some(usage), |parsed| {
        for warning in &parsed.warnings {
            eprintln!("WARN  NamedArgumentDefinition - {warning}");
        }
        let bound = TableArguments::bind(parsed).inspect_err(|_| usage.print_parse_error_usage())?;
        library::check_header_arguments(parsed)
            .inspect_err(|e| usage.print_read_interval_error_usage(parsed, e))?;
        crate::command_line_program_native::checkCommandLineHeader(parsed)?;
        withBoundVerbosity(bound.verbosity, || {
            let start = (!enabled(parsed, "QUIET", false)).then(Instant::now);
            let stamp = (start.is_some() && infoEnabled()).then(displayTime);
            let temp = checkedBoundTempPath(
                bound.temp.as_ref().map(GATKPath::asHtsPath),
                warnEnabled().then_some("VariantsToTable"),
            )?;
            withCheckedTempPath(parsed, crate::gkl_bgzf::Level::Launcher, temp.as_deref(), |temp| {
                if bound.retries < 0 {
                    return Err(exception("java.lang.IllegalArgumentException", "maxRetries must be >= 0"));
                }
                if let Some(stamp) = stamp {
                    printStartupMessage(parsed, &stamp, bound.retries);
                }
                let result = execute(parsed, bound, temp);
                if let Some(start) = start {
                    printCompletionMessage(start);
                }
                result
            })
        })
    })
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    crate::variant_walker::native::report(run_tool(args))
}
