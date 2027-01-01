//! Local JVM-free VariantWalker traversal through the pinned RuHTSJDK reader.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_path::GATKPath,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::{
    samtools::util::Locatable,
    variant::vcf::{VCFHeader, VCFStreamCursor, VCFStreamReader, VCFStreamRecord},
};
use std::{collections::BTreeMap, ffi::OsStr, path::Path, process::ExitCode};

pub(crate) fn user(error: impl ToString) -> Failure {
    Failure(2, error.to_string())
}

pub(crate) fn report(result: HtsResult<()>) -> ExitCode {
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            if matches!(err.0, 1 | 2) {
                crate::main_program::handleUserException(&err.1);
            } else {
                eprintln!("{}", err.1);
            }
            ExitCode::from(err.0)
        }
    }
}

/// Arguments shared by these local walkers. Unsupported engine options
/// are rejected before opening inputs, never sent to a Java executable.
pub(crate) fn arguments<'a, T: AsRef<OsStr>>(
    args: &'a [T],
    mut set: impl FnMut(&str, &'a str) -> HtsResult<()>,
) -> HtsResult<Vec<&'a str>> {
    // Barclay checks tagged option syntax before binding any values. An
    // equals sign in an option name is not a value separator. Keep ordinary
    // argv borrowed, including paths that happen to contain '='.
    if args.iter().any(|arg| {
        let bytes = arg.as_ref().as_encoded_bytes();
        bytes.first() == Some(&b'-') && bytes.contains(&b'=')
    }) {
        use rupicard_barclay::argparser::tagged_argument_parser::TaggedArgumentParser;
        let raw = args
            .iter()
            .map(|arg| {
                arg.as_ref()
                    .to_str()
                    .map(str::to_owned)
                    .ok_or("Invalid UTF-8 argument")
            })
            .collect::<Result<Vec<_>, _>>()?;
        TaggedArgumentParser::default()
            .preprocessTaggedOptions(&raw)
            .map_err(|error| Failure(1, error.message))?;
    }
    let mut intervals = Vec::new();
    let mut tokens = args
        .iter()
        .map(|s| s.as_ref().to_str().ok_or("Invalid UTF-8 argument"));
    while let Some(token) = tokens.next() {
        let token = token?;
        let (name, value) = match token.split_once('=') {
            Some(pair) => pair,
            None => (
                token,
                tokens
                    .next()
                    .ok_or_else(|| format!("Missing value for {token}"))??,
            ),
        };
        match name.trim_start_matches('-') {
            "L" | "intervals" => intervals.push(value),
            "QUIET" if matches!(value, "true" | "false") => {}
            "verbosity" if matches!(value, "ERROR" | "WARNING" | "INFO" | "DEBUG") => {}
            _ if name.starts_with('-') => set(name.trim_start_matches('-'), value)?,
            _ => return Err(format!("Unexpected argument {name}").into()),
        }
    }
    Ok(intervals)
}

pub(crate) fn set_once<'a>(
    slot: &mut Option<&'a str>,
    name: &str,
    value: &'a str,
) -> HtsResult<()> {
    if slot.replace(value).is_some() {
        return Err(format!("Argument {name} was specified more than once").into());
    }
    Ok(())
}

pub(crate) fn open(path: &str, indexed: bool) -> HtsResult<VCFStreamReader> {
    openLocal(Path::new(path), indexed, None, RecordProjection::Full)
}

pub(crate) enum RecordProjection {
    Full,
    Coordinates,
}

fn openLocal(
    path: &Path, indexed: bool, uri: Option<&str>, projection: RecordProjection,
) -> HtsResult<VCFStreamReader> {
    if !path.exists() {
        if let Some(uri) = uri {
            return Err(user(format!("Couldn't read file {uri}. Error was: It doesn't exist.")));
        }
        let absolute = std::path::absolute(path).map_err(user)?;
        return Err(user(format!(
            "Couldn't read file file://{}. Error was: It doesn't exist.",
            absolute.display()
        )));
    }
    let driving = uri.is_some();
    let local;
    let uri = match uri {
        Some(uri) => uri,
        None => {
            local = rupicard_jdk::java::io::file::path_uri(path).map_err(user)?;
            &local
        }
    };
    crate::feature_manager_native::checkDrivingVariantCodec(path, uri)?;
    let reader = match projection {
        RecordProjection::Full => VCFStreamReader::openWithRequirement(path, None, indexed),
        // The codec always retains END, validates primary fields, and
        // preserves ordinary BCF decoding. Skip unused attribute copies.
        RecordProjection::Coordinates => {
            VCFStreamReader::openProjectedVCF(path, None, indexed, |_| false, &[])
        }
    };
    reader.map_err(|e| {
        if driving { crate::feature_interval_iterator_native::drivingHeaderError(path, e) }
        else { user(e) }
    })
}

pub(crate) fn invalid_interval(spec: &str, lengths: &BTreeMap<String, i32>) -> Failure {
    const PREFIX: &str = "Badly formed genome unclippedLoc: ";
    if let Some((contig, bounds)) = spec.rsplit_once(':') {
        if let Some(length) = lengths.get(contig) {
            let parse = |raw: &str| {
                let digits = raw.replace(',', "");
                digits.parse::<i32>().map_err(|_| user(format!(
                    "{PREFIX}Failed to parse Genome Location string: {spec}: For input string: \"{digits}\""
                )))
            };
            let coords = if let Some((a, b)) = bounds.split_once('-') {
                parse(a).and_then(|start| parse(b).map(|end| (start, end)))
            } else if let Some(a) = bounds.strip_suffix('+') {
                parse(a).map(|start| (start, *length))
            } else {
                parse(bounds).map(|position| (position, position))
            };
            let (start, end) = match coords {
                Err(error) => return error,
                Ok(pair) => pair,
            };
            if start < 1 || start > end {
                return user(format!("{PREFIX}Failed to parse Genome Location string: {spec}: Invalid interval. Contig:{contig} start:{start} end:{end}"));
            }
            if end > *length {
                return user(format!("{PREFIX}Parameters to GenomeLocParser are incorrect:The genome loc coordinates {start}-{end} exceed the contig size ({length})"));
            }
        }
    }
    user(format!(
        "{PREFIX}Query interval \"{spec}\" is not valid for this input."
    ))
}

/// Default UNION and ALL interval merging. Query the index, preserving
/// dictionary order and suppressing records spanning two requested intervals.
pub(crate) fn intervals(header: &VCFHeader, specs: &[&str]) -> HtsResult<Vec<SimpleInterval>> {
    let mut collection =
        crate::interval_argument_collection_native::IntervalArgumentCollection::default();
    collection.intervalStrings.extend_from_slice(specs);
    collection.parseIntervals(header)
}

pub(crate) type Cursor<'a> = VCFStreamCursor<'a>;

pub(crate) fn cursor<'a>(
    reader: &'a mut VCFStreamReader,
    range: Option<&SimpleInterval>,
) -> HtsResult<Cursor<'a>> {
    cursorWithSource(reader, range, None)
}

fn cursorWithSource<'a>(
    reader: &'a mut VCFStreamReader,
    range: Option<&SimpleInterval>,
    path: Option<&Path>,
) -> HtsResult<Cursor<'a>> {
    match range {
        Some(i) => reader.query(i.getContig(), i.getStart(), i.getEnd()),
        None => reader.iterator(),
    }
    .map_err(|e| crate::feature_interval_iterator_native::drivingRecordError(path, e))
}

pub(crate) fn overlaps_previous(previous: Option<&SimpleInterval>, vc: &VCFStreamRecord) -> bool {
    previous.is_some_and(|last| {
        Some(last.getContig()) == vc.getContig()
            && last.getStart() <= vc.getEnd()
            && last.getEnd() >= vc.getStart()
    })
}

/// Borrow only the current record. GenomicsDB provides the site projection
/// before INFO and sample formatting, so consumers can request just alleles.
pub(crate) enum VariantSite<'a> {
    Local(&'a VCFStreamRecord),
    Combined(rugatk_genomicsdb::query_operations::variant_operations::Site<'a>),
}

pub(crate) fn traverse(
    input: &str,
    specs: &crate::interval_argument_collection_native::IntervalArgumentCollection<'_>,
    reference: Option<&str>,
    apply: impl FnMut(VariantSite<'_>) -> std::io::Result<()>,
) -> HtsResult<Vec<SimpleInterval>> {
    if let Some(workspace) = input.strip_prefix("gendb://") {
        return traverseGenomicsDB(Path::new(workspace), specs, reference, apply);
    }
    let reference = reference
        .map(crate::reference_context_native::ReferenceContext::new)
        .transpose()?;
    let reader = open(input, specs.intervalsSpecified())?;
    let ranges = drivingIntervals(reader.getHeader(), specs, reference.as_ref())?;
    traverseLocal(reader, ranges, reference, None, None, apply)
}

/// Only callers declaring a scalar GATKPath use this entry. Other walkers
/// pass literal file names to traverse() and retain their existing semantics.
pub(crate) fn traversePaths(
    input: Option<&GATKPath<'_>>,
    specs: &crate::interval_argument_collection_native::IntervalArgumentCollection<'_>,
    reference: Option<&GATKPath<'_>>,
    projection: RecordProjection,
    progress: Option<(&str, f64)>,
    apply: impl FnMut(VariantSite<'_>) -> std::io::Result<()>,
) -> HtsResult<Vec<SimpleInterval>> {
    let reference = reference.map(GATKPath::toPath).transpose()?;
    // The workspace scheme belongs to the database reader, not to the
    // local filesystem. Never reinterpret the workspace as a file URI.
    if let Some(workspace) = input.and_then(|path| path.getRawInputString().strip_prefix("gendb://")) {
        let reference = reference
            .map(|p| p.to_str().ok_or_else(|| user("Non-UTF-8 reference path")))
            .transpose()?;
        return traverseGenomicsDB(Path::new(workspace), specs, reference, apply);
    }
    let reference = reference
        .map(crate::reference_context_native::ReferenceContext::new)
        .transpose()?;
    // Barclay marks an explicit scalar null as supplied. It is the copy
    // constructor for the driving FeatureInput that rejects the null path.
    let input = input.ok_or_else(|| Failure(3,
        "java.lang.IllegalArgumentException: object cannot be null.".into()
    ))?;
    if let Some(tag) = input.getTag().filter(|_| crate::command_line_program_native::warnEnabled()) {
        eprintln!("WARN  FeatureInput - FeatureInput: user-provided tag name {tag} will be replaced with {}", super::DRIVING_VARIANT_FILE);
    }
    // FeatureDataSource opens the reader before asking it about the index.
    // The same reader retains any discovered index for subsequent queries.
    let path = input.toPath()?;
    let mut reader = openLocal(path, false, Some(input.getURIString()), projection)?;
    let indexed = reader.isQueryable().map_err(user)?;
    let name = input.getRawInputString();
    crate::required_interval_argument_collection::checkIndex(
        name, Some(super::DRIVING_VARIANT_FILE), indexed,
    )?;
    // GATKTool resolves intervals and validates dictionaries before
    // VariantWalker.onStartup calls setIntervalsForTraversal. Plain VCF
    // needs a queryable reader only for nonempty traversal intervals.
    let ranges = drivingIntervals(reader.getHeader(), specs, reference.as_ref())?;
    if !ranges.is_empty() && !indexed {
        return Err(user(format!("Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
    }
    traverseLocal(reader, ranges, reference, Some(path), progress, apply)
}

fn traverseLocal(
    mut reader: VCFStreamReader,
    ranges: Vec<SimpleInterval>,
    reference: Option<crate::reference_context_native::ReferenceContext>,
    path: Option<&Path>,
    progress: Option<(&str, f64)>,
    mut apply: impl FnMut(VariantSite<'_>) -> std::io::Result<()>,
) -> HtsResult<Vec<SimpleInterval>> {
    use crate::progress_meter::ProgressMeter;
    // Start only after the reader, intervals and dictionary are validated.
    let mut meter = match progress {
        Some((label, seconds)) if crate::command_line_program_native::infoEnabled() => {
            let mut meter = ProgressMeter::new(seconds)?;
            meter.setRecordLabel(label)?;
            meter.start()?;
            Some(meter)
        }
        Some((_, seconds)) => {
            // Logging level does not suppress argument validation.
            ProgressMeter::validateSeconds(seconds)?;
            None
        }
        None => None,
    };
    let mut pending = 0;
    let mut previous = None;
    for i in 0..ranges.len().max(1) {
        for row in cursorWithSource(&mut reader, ranges.get(i), path)? {
            let variant = row.map_err(|e| crate::feature_interval_iterator_native::drivingRecordError(path, e))?;
            if !overlaps_previous(previous, &variant) {
                // Both text decoders construct an immutable ReferenceBlock
                // only after checking the contig, positive start and end >=
                // start. Every other row, including BCF, still needs validation.
                match &variant {
                    VCFStreamRecord::ReferenceBlock { .. } => debug_assert!(
                        SimpleInterval::isValid(variant.getContig(), variant.getStart(), variant.getEnd())
                    ),
                    VCFStreamRecord::Parsed(_) => {
                        SimpleInterval::validatePositions(variant.getContig(), variant.getStart(), variant.getEnd())
                            .map_err(|e| Failure(3, e.to_string()))?;
                    }
                }
                apply(VariantSite::Local(&variant)).map_err(user)?;
                if let Some(meter) = &mut meter {
                    // Java checks the clock and retains a locus once per
                    // thousand accepted rows. Do not copy every contig.
                    pending += 1;
                    if pending == ProgressMeter::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS {
                        meter.update_by(
                            || Ok(variant.getContig().map(|c| (c.to_owned(), variant.getStart()))),
                            pending,
                        )?;
                        pending = 0;
                    }
                }
            }
        }
        previous = ranges.get(i);
    }
    if let Some(mut meter) = meter {
        if pending != 0 {
            meter.update_by(|| Ok(None), pending)?;
        }
        meter.stop()?;
    }
    reader.close().map_err(user)?;
    if let Some(reference) = reference {
        reference.close()?;
    }
    Ok(ranges)
}

/// GATK materializes the driving dictionary even without a reference
/// or interval arguments. Invalid contig names and lengths surface here.
pub(crate) fn drivingSequenceDictionary(
    header: &VCFHeader,
) -> HtsResult<Option<ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>> {
    use ruhtsjdk::htsjdk::variant::vcf::VCFHeaderLineError;
    header.getSequenceDictionary().map_err(|e| match e {
        VCFHeaderLineError::NumberFormat(_) | VCFHeaderLineError::Sam(_) =>
            crate::queryname_sam::exception(e.className(), e),
        _ => user(e),
    })
}

fn drivingIntervals(
    header: &VCFHeader,
    specs: &crate::interval_argument_collection_native::IntervalArgumentCollection<'_>,
    reference: Option<&crate::reference_context_native::ReferenceContext>,
) -> HtsResult<Vec<SimpleInterval>> {
    let dictionary = drivingSequenceDictionary(header)?;
    let ranges = match dictionary.as_ref() {
        Some(dict) if specs.intervalsSpecified() => specs.getTraversalParameters(dict)?,
        _ => specs.parseIntervals(header)?,
    };
    if let (Some(reference), Some(dict)) = (reference, dictionary.as_ref()) {
        validateReferenceDictionary(reference, dict)?;
    }
    Ok(ranges)
}

fn validateReference(
    reference: &crate::reference_context_native::ReferenceContext,
    header: &VCFHeader,
) -> HtsResult<()> {
    if let Some(dict) = header.getSequenceDictionary().map_err(user)? {
        validateReferenceDictionary(reference, &dict)?;
    }
    Ok(())
}

fn validateReferenceDictionary(
    reference: &crate::reference_context_native::ReferenceContext,
    dict: &ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
) -> HtsResult<()> {
    use crate::{gatk_tool_native::sequences, sequence_dictionary_utils::validateDictionaries};
    validateDictionaries(
        "reference",
        &sequences(reference.getSequenceDictionary()?)?,
        "features",
        &sequences(dict)?,
        false,
    )
}

/// One visit per combined gVCF range, including reference blocks.
fn traverseGenomicsDB(
    workspace: &Path,
    specs: &crate::interval_argument_collection_native::IntervalArgumentCollection<'_>,
    reference: Option<&str>,
    mut apply: impl FnMut(VariantSite<'_>) -> std::io::Result<()>,
) -> HtsResult<Vec<SimpleInterval>> {
    use crate::{
        feature_data_source_native::getGenomicsDBFeatureReader,
        genomicsdb_options::GenomicsDBOptions, reference_context_native::ReferenceContext,
    };
    use ruhtsjdk::htsjdk::variant::vcf::VCFIteratorBuilder;
    let path = reference
        .ok_or_else(|| user("You must provide a reference if you want to load from GenomicsDB"))?;
    let reference = ReferenceContext::new(path)?;
    let options = GenomicsDBOptions::withArguments(Some(path), Default::default())?;
    let reader = getGenomicsDBFeatureReader(workspace, options)?;
    let stream = reader.headerStream().map_err(user)?;
    let rows = VCFIteratorBuilder::new().open(stream).map_err(user)?;
    validateReference(&reference, rows.getHeader())?;
    let ranges = specs.parseIntervals(rows.getHeader())?;
    let mut visit =
        |config: &rugatk_genomicsdb::genomicsdb::query_variants::ExportConfiguration,
         contig: &str,
         start: i32,
         end: i32|
         -> HtsResult<()> {
            let meta = config.metadata(contig).map_err(user)?;
            config
                .visit_sites(&meta, contig, start.into(), end.into(), |site| {
                    apply(VariantSite::Combined(site))
                })
                .map_err(|e| Failure(3, e.to_string()))
        };
    if ranges.is_empty() {
        for (config, range) in reader.whole_partitions() {
            let range = range.ok_or_else(|| Failure(69, "Expected a contig partition".into()))?;
            visit(config, range.getContig(), range.getStart(), range.getEnd())?;
        }
    } else {
        // Each GenomicsDB query clips both ends to its requested range.
        // The ranges have already been sorted and made disjoint.
        for range in &ranges {
            for (config, contig, start, end) in reader.partitions_for(range) {
                visit(config, contig, start, end)?;
            }
        }
    }
    reference.close()?;
    Ok(ranges)
}
