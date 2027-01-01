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
    variant_walker_base_native::{enabled, internal, TableProjection, TextTraversal, OPTIONS as WALKER_OPTIONS},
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

    #[inline]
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

#[inline]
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

// Quality rendering is an exact JDK conversion. The IEEE bits include
// the sign of zero. Keep the first value outside the map for uniform data,
// and cap the cache for streams with many distinct values.
#[derive(Default)]
struct QualityText {
    primary: Option<(u64, String)>,
    more: std::collections::HashMap<u64, String>,
}

impl QualityText {
    fn render(&mut self, value: f64) -> &str {
        let bits = value.to_bits();
        let first = self.primary.get_or_insert_with(|| (bits, double::toString(value)));
        if first.0 == bits { return &first.1; }
        if self.more.len() < 16_384 {
            return self.more.entry(bits).or_insert_with(|| double::toString(value));
        }
        if let Some(text) = self.more.get(&bits) { return text; }
        *first = (bits, double::toString(value));
        &first.1
    }
}

// Compile the fixed columns once. Both the single-row hot path and
// mixed field lists use the same rendering and splitting logic.
#[derive(Clone, Copy)]
enum FixedColumn { Chrom, Pos, Id, Ref, Alt, Qual, Filter }

impl FixedColumn {
    fn parse(field: &str) -> Option<Self> {
        Some(match field {
            "CHROM" => Self::Chrom,
            "POS" => Self::Pos,
            "ID" => Self::Id,
            "REF" => Self::Ref,
            "ALT" => Self::Alt,
            "QUAL" => Self::Qual,
            "FILTER" => Self::Filter,
            _ => return None,
        })
    }
}

#[inline]
fn fixedSite(
    vc: &VariantContext,
    column: FixedColumn,
    records: &mut [Record],
    split: bool,
    qualityText: &mut QualityText,
) {
    let info = vc.getCommonInfo();
    match column {
        FixedColumn::Chrom => text(records, vc.getContig()),
        FixedColumn::Pos => scalar(records, vc.getStart()),
        FixedColumn::Ref => {
            let reference = vc.getReference();
            match std::str::from_utf8(reference.getDisplayBases()) {
                Ok(bases) => text(records, bases),
                Err(_) => text(records, &reference.getDisplayString()),
            }
        }
        FixedColumn::Alt => {
            let alleles = vc.getAlternateAlleles();
            if alleles.is_empty() && !split {
                text(records, ".");
            } else if let [allele] = alleles {
                // The display representation is the stored token except for
                // no-call or reference markers. Keep Display for those cases.
                match std::str::from_utf8(allele.getDisplayBases()) {
                    Ok(s) if !allele.isNoCall() && !allele.isReference() => text(records, s),
                    _ => scalar(records, allele),
                }
            } else {
                addList(records, alleles, appendDisplay);
            }
        }
        FixedColumn::Qual => {
            // Long runs of reference records have identical missing QUAL.
            // Compare bits so the JDK spelling of -0.0 survives a cache hit.
            let value = info.getPhredScaledQual();
            text(records, qualityText.render(value));
        }
        FixedColumn::Filter if !info.isFiltered() => text(records, "PASS"),
        FixedColumn::Filter => textList(records, vc.filtersInIterationOrder()),
        FixedColumn::Id => text(records, vc.getID()),
    }
}

#[inline]
fn site(
    vc: &VariantContext,
    field: &str,
    records: &mut [Record],
    split: bool,
    error: bool,
    qualityText: &mut QualityText,
) -> HtsResult<bool> {
    if let Some(column) = FixedColumn::parse(field) {
        fixedSite(vc, column, records, split, qualityText);
        return Ok(false);
    }
    variableSite(vc, field, records, error)
}

// Keep the fixed fields inline without duplicating the dynamic INFO
// lookup, wildcard expansion or the computed-value diagnostics.
fn variableSite(
    vc: &VariantContext,
    field: &str,
    records: &mut [Record],
    error: bool,
) -> HtsResult<bool> {
    let info = vc.getCommonInfo();
    match field {
        "EVENTLENGTH" => {
            let mut maxLength = 0i32;
            for a in vc.getAlternateAlleles() {
                let length = a.length() - vc.getReference().length();
                if length.abs() > maxLength.abs() { maxLength = length; }
            }
            scalar(records, maxLength);
        }
        "TRANSITION" => {
            let result = if vc.isSNP() && vc.isBiallelic() {
                i32::from(isTransition(vc.getReference().getBases()[0], vc.getAlternateAlleles()[0].getBases()[0]))
            } else { -1 };
            scalar(records, result);
        }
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
            // Only values from the INFO branch are independent of the
            // current alleles, calls, ID, position and quality.
            return Ok(true);
        }
    }
    Ok(false)
}

struct SampleColumn {
    name: String,
    offset: Option<usize>,
    display: Option<String>,
}

impl SampleColumn {
    fn label(&self) -> &str { self.display.as_deref().unwrap_or(&self.name) }
}

fn fixedColumn(field: &str) -> bool {
    FixedColumn::parse(field).is_some()
}

// Built-ins are computed from the record even if an INFO declaration
// has the same name. The renderer also checks independence before storing.
fn recordColumn(field: &str) -> bool {
    fixedColumn(field) || matches!(field,
        "EVENTLENGTH" | "TRANSITION" | "HET" | "HOM-REF" | "HOM-VAR" | "NO-CALL"
        | "TYPE" | "VAR" | "NSAMPLES" | "NCALLED" | "MULTI-ALLELIC" | "SAMPLE_NAME")
}

fn infoRange(fields: &[String]) -> std::ops::Range<usize> {
    let start = fields.iter().take_while(|f| recordColumn(f)).count();
    let trailing = fields[start..].iter().rev().take_while(|f| recordColumn(f)).count();
    start..fields.len() - trailing
}

// A dense, ordered sample table can borrow decimal fields from a deferred
// text record. Only accept tokens whose ordinary parse and formatting are
// exact inverses. All other cases use the regular codec on the original row.
struct TableFormat {
    selected: Vec<usize>,
    samples: usize,
    // The ten possible field indices fit in ten bytes. A small, owned
    // layout keeps repeated one-sample rows inexpensive.
    firstLayout: Option<(String, [u8; 10], usize, bool)>,
}

impl TableFormat {
    fn field(key: &str) -> Option<usize> {
        Some(match key {
            "GT" => 0,
            "AD" => 1,
            "DP" => 2,
            "GQ" => 3,
            "PL" => 4,
            // Extended attributes are string-valued. Only accept numeric
            // tokens for which both VCF text decoders leave the bytes intact.
            "PS" => 5,
            "ADALL" => 6,
            "MIN_DP" => 7,
            _ => return None,
        })
    }

    fn ordered(
        header: &VCFHeader, samples: &[SampleColumn], keys: &[String],
    ) -> Option<Self> {
        if samples.is_empty() || keys.is_empty() || !header.samplesWereAlreadySorted()
            || samples.len() != header.getGenotypeSamples().len()
            || samples.iter().enumerate().any(|(i, s)| {
                s.offset != Some(i) || s.name != header.getGenotypeSamples()[i]
            })
        {
            return None;
        }
        let selected = keys.iter().map(|key| Self::field(key)).collect::<Option<_>>()?;
        Some(Self { selected, samples: samples.len(), firstLayout: None })
    }

    // Find the end of each value while checking the decimal spelling.
    // The caller has already consumed GT and its first colon. A missing
    // suffix is legal, whereas a trailing colon introduces an empty token.
    #[inline]
    fn numeric<'a, const EXTENDED: bool>(
        text: &'a str, fields: &[u8], values: &mut [&'a str; 8],
    ) -> Option<&'a str> {
        let bytes = text.as_bytes();
        let mut at = 0;
        for &key in fields {
            let index = usize::from(key);
            let start = at;
            if EXTENDED && index >= values.len() {
                // Unselected extended text does not affect the primary
                // fields. Leave escapes, empty values and non-ASCII on
                // the original parser, including any diagnostics.
                while let Some(&b) = bytes.get(at) {
                    if !b.is_ascii_alphanumeric() && !matches!(b, b'_' | b'.' | b'-' | b'|' | b'/') { break; }
                    at += 1;
                }
                if at == start { return None; }
            } else if bytes.get(at) == Some(&b'.') {
                at += 1;
            } else {
                loop {
                    let first = *bytes.get(at)?;
                    if !first.is_ascii_digit() { return None; }
                    let begin = at;
                    at += 1;
                    while bytes.get(at).is_some_and(u8::is_ascii_digit) { at += 1; }
                    // Every nine-digit unsigned value fits in i32.
                    // Signs, leading zeros, escapes and fractions need
                    // the complete codec and its normal formatting.
                    if at - begin > 9 || (first == b'0' && at - begin > 1) { return None; }
                    if !matches!(index, 1 | 4 | 6) || bytes.get(at) != Some(&b',') { break; }
                    at += 1;
                }
                values[index] = &text[start..at];
            }
            match bytes.get(at) {
                None | Some(b'\t') => return Some(&text[at..]),
                Some(b':') => at += 1,
                _ => return None,
            }
        }
        None
    }

    // Only the column names and order are reusable. Every value and
    // allele index still belongs to one specific row.
    fn layout(&mut self, schema: &str) -> Option<([u8; 10], usize, bool)> {
        if let Some((text, order, width, extended)) = &self.firstLayout {
            if text == schema { return Some((*order, *width, *extended)); }
        }
        let mut order = [0; 10];
        let mut seen = [false; 10];
        let mut width = 0;
        for key in schema.split(':') {
            // These two extended strings are safe to skip only when not
            // requested. An explicit selection cannot pass field() above.
            let index = match key {
                "PGT" => 8,
                "PID" => 9,
                _ => Self::field(key)?,
            };
            if seen[index] { return None; }
            seen[index] = true;
            order[width] = index as u8;
            width += 1;
        }
        if width == 0 || order[0] != 0 { return None; }
        let extended = seen[8] || seen[9];
        if self.firstLayout.is_none() {
            self.firstLayout = Some((schema.to_owned(), order, width, extended));
        }
        Some((order, width, extended))
    }

    fn append(&mut self, vc: &VariantContext, record: &mut Record) -> Option<()> {
        let raw = vc.getGenotypes().getUnparsedGenotypeData::<String>()?;
        if vc.getNSamples() as usize != self.samples { return None; }
        // The numeric scanner leaves the next tab unconsumed. Avoid
        // searching a second time for the end of every sample. A missing,
        // empty or extra column must still reach the regular decoder.
        let (schema, tail) = raw.split_once('\t')?;
        let (order, width, extended) = self.layout(schema)?;
        let fields = &order[1..width];
        // The FORMAT declaration applies to every sample in the row.
        // Select the scanner once so the decimal-only path does not
        // check for unused text on every token of every sample.
        if extended {
            self.appendSamples::<true>(vc, record, tail, fields)
        } else {
            self.appendSamples::<false>(vc, record, tail, fields)
        }
    }

    #[inline]
    fn appendCall(cell: &mut String, first: &str, pair: Option<(u8, &str)>) {
        let Some((separator, second)) = pair else {
            cell.push_str(first);
            return;
        };
        // A valid single-byte str is ASCII. Append both bytes and the
        // checked slash or pipe without two variable-size string copies.
        if let ([a], [b]) = (first.as_bytes(), second.as_bytes()) {
            cell.reserve(3);
            cell.push(char::from(*a));
            cell.push(char::from(separator));
            cell.push(char::from(*b));
        } else {
            cell.push_str(first);
            cell.push(char::from(separator));
            cell.push_str(second);
        }
    }

    fn appendSamples<const EXTENDED: bool>(
        &self, vc: &VariantContext, record: &mut Record, mut tail: &str, fields: &[u8],
    ) -> Option<()> {
        // Genotype fields reuse a small set of immutable display strings.
        // Keep this lookup local to the record. An index outside the table
        // or a non-UTF-8 allele still requires the ordinary codec.
        let mut display = [None; 10];
        for (slot, allele) in display.iter_mut().zip(vc.getAlleles()) {
            *slot = Some(if allele.isNoCall() {
                "."
            } else {
                std::str::from_utf8(allele.getBases()).ok()?
            });
        }
        let bases = |b: u8| {
            if b == b'.' { Some(".") }
            else { *display.get(usize::from(b.wrapping_sub(b'0')))? }
        };
        // This terminal renderer is used only for ordinary (non-molten)
        // table rows. The caller restores the checkpoint on any fallback.
        if record.cells.is_some() { return None; }
        let mut separate = record.used != 0;
        // Resolve the common GT-first selection once for the whole row.
        // Reordered or repeated GT still follows the general ordered loop.
        let after_call = self.selected.strip_prefix(&[0]).filter(|rest| !rest.contains(&0));
        let cell = &mut record.text;
        for i in 0..self.samples {
            let sample = if i == 0 { tail } else { tail.strip_prefix('\t')? };
            let (first, pair, consumed) = match sample.as_bytes() {
                [a, sep @ (b'/' | b'|'), b, ..] => (bases(*a)?, Some((*sep, bases(*b)?)), 3),
                [a, ..] => (bases(*a)?, None, 1),
                _ => return None,
            };
            let mut cells = [MISSING_DATA; 8];
            tail = match sample.as_bytes().get(consumed) {
                None | Some(b'\t') => &sample[consumed..],
                Some(b':') => Self::numeric::<EXTENDED>(&sample[consumed + 1..], fields, &mut cells)?,
                _ => return None,
            };
            if let Some(fields) = after_call {
                if separate { cell.push('\t'); } else { separate = true; }
                Self::appendCall(cell, first, pair);
                for &index in fields {
                    cell.push('\t');
                    cell.push_str(cells[index]);
                }
            } else {
                for &index in &self.selected {
                    if separate { cell.push('\t'); } else { separate = true; }
                    if index == 0 {
                        Self::appendCall(cell, first, pair);
                    } else {
                        cell.push_str(cells[index]);
                    }
                }
            }
        }
        if !tail.is_empty() { return None; }
        record.used += self.samples * self.selected.len();
        Some(())
    }
}


struct VariantsToTable {
    tableFormat: Option<TableFormat>,
    infoColumns: std::ops::Range<usize>,
    fixedColumns: Option<Vec<FixedColumn>>,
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
    qualityText: QualityText,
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
        let asGenotypeFieldsToTake: Vec<_> = specificGenotype.into_iter().map(|key| {
            let count = header.getFormatHeaderLine(&key).map(|line| line.getCountType());
            (key, count)
        }).collect();
        Ok(Self {
            tableFormat: if !split && !molten && asGenotypeFieldsToTake.is_empty()
                && !enabled(args, "error-if-missing-data", false)
            {
                TableFormat::ordered(header, &samples, &genotype)
            } else { None },
            infoColumns: infoRange(&fields),
            fixedColumns: fields.iter().map(|field| FixedColumn::parse(field)).collect(),
            fieldsToTake: fields, asFieldsToTake,
            genotypeFieldsToTake: genotype, asGenotypeFieldsToTake, samples,
            splitMultiAllelic: split, moltenizeOutput: molten,
            errorIfMissingData: enabled(args, "error-if-missing-data", false),
            showFiltered: enabled(args, "show-filtered", false),
            nRecords: 0, records: Vec::new(), qualityText: QualityText::default(),
        })
    }

    // The pinned codec only emits a reference block for canonical text with
    // a decimal position, one reference base, a single alternate, missing
    // quality and an unfiltered record. All other rows use apply().
    fn applyEncoded(&mut self, line: &str, out: &mut impl Write) -> HtsResult<()> {
        let mut cells = line.split('\t');
        let mut next = || cells.next().ok_or_else(|| internal("Incomplete validated text record"));
        let chrom = next()?;
        let pos = next()?;
        let id = next()?;
        let reference = next()?;
        let alternate = next()?;
        self.nRecords = self.nRecords.wrapping_add(1);
        if self.records.is_empty() { self.records.push(Record::new(false)); }
        let record = &mut self.records[0];
        record.clear();
        for key in &self.fieldsToTake {
            let value = match key.as_str() {
                "CHROM" => chrom,
                "POS" => pos,
                "ID" => id,
                "REF" => reference,
                "ALT" => alternate,
                "QUAL" => self.qualityText.render(VariantContext::NO_LOG10_PERROR * -10.0 + 0.0),
                "FILTER" => "PASS",
                _ => return Err(internal("Unexpected field in encoded text projection")),
            };
            record.next().push_str(value);
        }
        out.write_all(record.text.as_bytes()).map_err(internal)?;
        out.write_all(b"\n").map_err(internal)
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
        if let (Some(columns), [record]) = (&self.fixedColumns, &mut *records) {
            for &column in columns {
                fixedSite(vc, column, std::slice::from_mut(record), self.splitMultiAllelic, &mut self.qualityText);
            }
        } else if let Some(slot) = vc.tableInfoCell() {
            // Render the row-specific prefix and suffix in their original
            // order. Reuse only a contiguous run of independent INFO cells.
            let (before, rest) = self.fieldsToTake.split_at(self.infoColumns.start);
            let (info, after) = rest.split_at(self.infoColumns.len());
            for field in before {
                site(vc, field, records, false, false, &mut self.qualityText)?;
            }
            if let Some(cells) = slot.get() {
                records[0].text.push_str(cells);
                records[0].used += info.len();
            } else {
                let start = records[0].text.len();
                let mut independent = true;
                for field in info {
                    independent &= site(vc, field, records, false, false, &mut self.qualityText)?;
                }
                let suffix = &records[0].text[start..];
                if independent && suffix.len() <= 2048 {
                    let _ = slot.set(suffix.to_owned());
                }
            }
            for field in after {
                site(vc, field, records, false, false, &mut self.qualityText)?;
            }
        } else {
            for field in &self.fieldsToTake {
                site(vc, field, records, self.splitMultiAllelic, self.errorIfMissingData, &mut self.qualityText)?;
            }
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
        if let (Some(format), [record]) = (&mut self.tableFormat, &mut *records) {
            let checkpoint = (record.text.len(), record.used);
            if format.append(vc, record).is_some() {
                record.text.push('\n');
                return out.write_all(record.text.as_bytes()).map_err(internal);
            }
            // Never emit a partial row. The normal decoder owns all diagnostics.
            record.text.truncate(checkpoint.0);
            record.used = checkpoint.1;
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
                record.text.push('\n');
                out.write_all(record.text.as_bytes()).map_err(internal)?;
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

fn supportsEncodedText(args: &ParsedArguments<'_>) -> bool {
    let fields = args.values("fields");
    !fields.is_empty()
        && fields.iter().all(|key| matches!(key.as_str(), "CHROM" | "POS" | "ID" | "REF" | "ALT" | "QUAL" | "FILTER"))
        && args.values("genotype-fields").is_empty()
        && args.values("asFieldsToTake").is_empty()
        && args.values("asGenotypeFieldsToTake").is_empty()
        && !enabled(args, "moltenize", false)
        && !enabled(args, SPLIT_MULTI_ALLELIC_LONG_NAME, false)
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
        // Empty fields trigger header expansion and may consume arbitrary INFO.
        let fields = args.values("fields");
        let site_columns = !fields.is_empty()
            && args.values("genotype-fields").is_empty()
            && args.values("asFieldsToTake").is_empty()
            && args.values("asGenotypeFieldsToTake").is_empty()
            && fields.iter().all(|field| fixedColumn(field));
        // Wildcards need all matching keys. A missing-field error also
        // renders the complete record, including unrequested attributes.
        let table = if site_columns {
            Some(&[][..])
        } else if !fields.is_empty() && fields.len() <= 8
            && args.values("asFieldsToTake").is_empty()
            && !enabled(args, "error-if-missing-data", false)
            && !fields.iter().any(|f| f.ends_with('*'))
        {
            Some(&fields[..])
        } else {
            None
        };
        // Wildcards also read the whole INFO map. An exact raw token
        // can reuse the fully sorted, de-duplicated rendering after the
        // first successful row. Strict errors retain the original map.
        let wildcard = fields.iter().any(|f| f.ends_with('*'))
            && fields.iter().all(|f| fixedColumn(f) || f.ends_with('*'));
        let reusable = args.values("asFieldsToTake").is_empty()
            && args.values("asGenotypeFieldsToTake").is_empty()
            && !enabled(args, SPLIT_MULTI_ALLELIC_LONG_NAME, false)
            && !enabled(args, "moltenize", false)
            && !enabled(args, "error-if-missing-data", false);
        // A single contiguous INFO run is independent of site columns on
        // either side. Keep genotype data for all computed fields.
        let selected = &fields[infoRange(fields)];
        let no_calls = args.values("genotype-fields").is_empty();
        let projection = if reusable && (table.is_some() || wildcard)
            && !selected.is_empty() && selected.iter().all(|f| !recordColumn(f))
        {
            let site_only = no_calls && fields.iter().all(|f| !recordColumn(f) || fixedColumn(f));
            Some(TableProjection::InfoColumns(selected, site_only))
        } else if reusable && no_calls && (fields.is_empty() || wildcard) {
            Some(if wildcard { TableProjection::Wildcard } else { TableProjection::Default })
        } else {
            table.map(TableProjection::Columns)
        };
        let active = walker.insert(TextTraversal::newForTraversal(
            args, &mut Vec::new(), bound.intervals,
            bound.variant.as_ref().map(GATKPath::asHtsPath),
            reference.as_ref(), master.as_ref(), inputs, temp, supportsEncodedText(args), projection,
        )?);
        writeTable(args, active, bound.mode, bound.seconds, reads.is_some())
    })();
    // Close in GATKTool.onShutdown order even if initialization or writing
    // failed. Preserve the original failure over a later close error.
    info(format_args!("Shutting down engine"));
    let closeReference = reference.map_or(Ok(()), ReferenceContext::close);
    let closeReads = reads.as_mut().map_or(Ok(()), |source| source.close());
    let closeFeatures = walker.map_or(Ok(()), TextTraversal::close);
    run.and(closeReference).and(closeReads).and(closeFeatures)
}

fn writeTable(
    args: &ParsedArguments<'_>, walker: &mut TextTraversal, mode: Mode, seconds: f64,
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
    let status = walker.traverse(
        &mut (&mut tool, &mut out, &mut meter),
        |(tool, out, meter), vc| {
            tool.apply(vc, *out)?;
            if progress {
                meter.update(|| Ok(Some((vc.getContig().to_owned(), vc.getStart()))))?;
            }
            Ok(())
        },
        |(tool, out, meter), line, contig, start| {
            tool.applyEncoded(line, *out)?;
            if progress {
                meter.update(|| Ok(Some((contig.to_owned(), start))))?;
            }
            Ok(())
        },
    ).and_then(|()| meter.stop());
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
        // Required fields are checked after binding and plugin resolution.
        // Only the active read filters contribute conditional arguments.
        for name in ["output", "variant"] {
            if !parsed.has(name) {
                usage.print_read_filter_usage(parsed);
                return Err(Failure(1, format!("Argument {name} was missing: Argument '{name}' is required")));
            }
        }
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
