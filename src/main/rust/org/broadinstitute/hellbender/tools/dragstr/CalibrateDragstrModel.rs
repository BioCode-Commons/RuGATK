//! DRAGstr calibration over local indexed reads and indexed STR loci.
#![allow(non_snake_case)]
use crate::{
    dragstr_hyper_parameters::{integer, DragstrHyperParameters},
    dragstr_locus_case::DragstrLocusCase,
    dragstr_locus_cases::DragstrLocusCases,
    dragstr_params::DragstrParams,
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    queryname_sam::{exception, getCommandLineWithSpecialArguments, run_cli_with_temp, sam_error},
    read_walker_native::open_reader,
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    sequence_dictionary_utils::{compareDictionaries, SequenceDictionaryCompatibility},
    simple_interval::SimpleInterval,
    str_table_file::STRTableFile,
    stratified_dragstr_locus_cases::StratifiedDragstrLocusCases,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator, FactorySamReader, SAMRecord, SamReader};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsString,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
    process::ExitCode,
};

const FIELDS: &[Spec<'static>] = &[
    Spec::new("gp-values", "", false, false),
    Spec::new("api-values", "", false, false),
    Spec::new("gop-values", "", false, false),
    Spec::new("het-to-hom-ratio", "", false, false),
    Spec::new("min-loci-count", "", false, false),
    Spec::new("api-mono-threshold", "", false, false),
    Spec::new("max-period", "", false, false),
    Spec::new("max-repeats", "", false, false),
    Spec::new("minimum-depth", "md", false, false),
    Spec::new("pileup-padding", "", false, false),
    Spec::new("sampling-min-mq", "", false, false),
    Spec::new("str-table-path", "str", false, false).required(),
    Spec::new("parallel", "", true, false),
    Spec::new("threads", "", false, false),
    Spec::new("shard-size", "", false, false),
    Spec::new("down-sample-size", "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("debug-sites-output", "", false, false),
    Spec::new("force-estimation", "", true, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("input", "I", false, true).required(),
    Spec::new("read-index", "", false, false),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("tmp-dir", "", false, false),
    Spec::new("verbosity", "verbosity", false, false),
    Spec::new("QUIET", "", true, false),
    Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
];
fn getCommandLine(args: &ParsedArguments) -> String {
    getCommandLineWithSpecialArguments(
        "CalibrateDragstrModel",
        args,
        &[
            ("gp-values", Some("10:1.0:50")),
            ("api-values", Some("0:1.0:40")),
            ("gop-values", Some("10:.25:50")),
            ("het-to-hom-ratio", Some("2.0")),
            ("min-loci-count", Some("50")),
            ("api-mono-threshold", Some("3")),
            ("max-period", Some("8")),
            ("max-repeats", Some("20")),
            ("minimum-depth", Some("10")),
            ("pileup-padding", Some("5")),
            ("sampling-min-mq", Some("20")),
            ("str-table-path", None),
            ("parallel", Some("false")),
            ("threads", Some("0")),
            ("shard-size", Some("1000000")),
            ("down-sample-size", Some("4096")),
            ("output", None),
            ("debug-sites-output", None),
            ("force-estimation", Some("false")),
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
        ],
        true,
    )
}

struct EquivalentReadSet {
    start: i32,
    end: i32,
    mq: i32,
    supplementary: bool,
    indels: Vec<(i32, i32)>,
}
impl EquivalentReadSet {
    fn of(read: SAMRecord) -> HtsResult<Option<Self>> {
        let flags = read.getFlags();
        if flags & (0x4 | 0x100 | 0x200) != 0 {
            return Ok(None);
        }
        let start = read.getAlignmentStart();
        let end = read.getAlignmentEnd().map_err(sam_error)?;
        if start > end {
            return Ok(None);
        }
        let mq = crate::dragen_mapping_quality_native::apply(&read)?;
        let mut indels = Vec::new();
        let mut pos = start;
        for e in read.getCigar().map_err(sam_error)?.getCigarElements() {
            let n = e.getLength();
            let op = e.getOperator();
            match op {
                // An insertion lies between the preceding and current
                // reference bases, so both flanking loci overlap it.
                CigarOperator::I => indels.push((pos - 1, pos)),
                CigarOperator::D => indels.push((pos, pos + n - 1)),
                _ => (),
            }
            if op.consumesReferenceBases() {
                pos += n;
            }
        }
        Ok(Some(Self {
            start,
            end,
            mq,
            supplementary: flags & 0x800 != 0,
            indels,
        }))
    }
}
fn streamShardCasesStats(
    shard: &SimpleInterval,
    reader: &mut FactorySamReader<'_>,
    table: &STRTableFile,
    params: &DragstrHyperParameters,
    result: &mut StratifiedDragstrLocusCases,
) -> HtsResult<()> {
    let mut loci = table.locusReader(shard)?;
    let Some(mut locus) = loci.readRecord()? else {
        return Ok(());
    };
    if params.strPadding < 0 {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            "padding must be 0 or greater",
        ));
    }
    let length = reader
        .getFileHeader()
        .and_then(|h| h.getSequenceDictionary().getSequence(shard.getContig()))
        .ok_or("Missing read contig")?
        .getSequenceLength();
    let mut reads = reader
        .querySequence(shard.getContig(), shard.getStart(), shard.getEnd(), false)
        .map_err(user)?;
    let mut active = Vec::<EquivalentReadSet>::new();
    loop {
        let start = locus.start as i32;
        let end = locus.getEnd() as i32;
        active.retain(|r| r.end >= start);
        while active.last().is_none_or(|r| r.start <= end) {
            let Some(raw) = reads.next() else { break };
            if let Some(record) = EquivalentReadSet::of(raw.map_err(user)?)? {
                if record.end >= start {
                    active.push(record);
                }
            }
        }
        let left = start.saturating_sub(params.strPadding).max(1);
        let right = end.saturating_add(params.strPadding).min(length);
        let mut case = DragstrLocusCase::create(locus);
        for r in &active {
            if r.start > left || r.end < right {
                continue;
            }
            case.depth += 1;
            case.minMQ = case.minMQ.min(r.mq);
            case.nSup += i32::from(r.supplementary);
            case.indels += r
                .indels
                .iter()
                .filter(|&&(a, b)| a <= end && b >= start)
                .count() as i32;
        }
        result.add(case)?;
        let Some(next) = loci.readRecord()? else {
            break;
        };
        locus = next;
    }
    Ok(())
}
fn shardIntervals(ranges: Vec<SimpleInterval>, size: i32) -> HtsResult<Vec<SimpleInterval>> {
    let mut out = Vec::new();
    let size = i64::from(size);
    let threshold = (3 * size + 1) / 2;
    for range in ranges {
        let end = i64::from(range.getEnd());
        let mut start = i64::from(range.getStart());
        while start < end - threshold + 1 {
            out.push(
                SimpleInterval::new(
                    Some(range.getContig()),
                    start as i32,
                    (start + size - 1) as i32,
                )
                .map_err(user)?,
            );
            start += size;
        }
        out.push(
            SimpleInterval::new(Some(range.getContig()), start as i32, end as i32).map_err(user)?,
        );
    }
    Ok(out)
}
fn collectCaseStatsParallel(
    shards: &[SimpleInterval],
    table: &STRTableFile,
    threads: usize,
    input: &str,
    index: Option<&str>,
    reference: &Path,
    params: &DragstrHyperParameters,
) -> HtsResult<StratifiedDragstrLocusCases> {
    let mut result = StratifiedDragstrLocusCases::make(params.maxPeriod, params.maxRepeatLength);
    if shards.is_empty() {
        return Ok(result);
    }
    let n = threads.min(shards.len()).max(1);
    let order = crate::interleaving_list_spliterator::reduction_order(shards.len(), n);
    let mut parts = std::thread::scope(|scope| -> HtsResult<Vec<_>> {
        let mut handles = Vec::new();
        for chunk in order.chunks(order.len().div_ceil(n)) {
            handles.push(scope.spawn(move || -> HtsResult<_> {
                let mut reader = open_reader(input, index, Some(reference), "SILENT", true)?;
                let mut data =
                    StratifiedDragstrLocusCases::make(params.maxPeriod, params.maxRepeatLength);
                for &i in chunk {
                    streamShardCasesStats(&shards[i], &mut reader, table, params, &mut data)?;
                }
                reader.close().map_err(user)?;
                Ok(data)
            }));
        }
        handles
            .into_iter()
            .map(|t| {
                t.join()
                    .map_err(|_| Failure(3, "STR shard collection failed".into()))?
            })
            .collect()
    })?;
    for part in parts.drain(..) {
        result.addAll(part);
    }
    Ok(result)
}
fn outputSiteDetails(out: &mut impl Write, case: &DragstrLocusCase, fate: &str) -> HtsResult<()> {
    let r = &case.locus;
    writeln!(
        out,
        "{}:{}\t{}\t{}\t{}\t{}\t{}\t{}\t{fate}",
        r.chromosomeIndex,
        r.start - 1,
        r.period,
        r.getRepeats(),
        case.depth,
        case.indels,
        case.minMQ,
        case.nSup
    )
    .map_err(user)
}
fn downSample(
    bin: &mut DragstrLocusCases,
    minBit: i32,
    limit: usize,
    out: &mut Option<BufWriter<File>>,
) -> HtsResult<()> {
    if bin.cases.len() <= limit {
        return Ok(());
    }
    if minBit > 64 {
        return Err(exception(
            "java.lang.NegativeArraySizeException",
            (64 - minBit).to_string(),
        ));
    }
    let mut counts = [0usize; 64];
    let mut size = 0;
    for c in &bin.cases {
        if c.depth <= 0 {
            continue;
        }
        size += 1;
        let first = (c.locus.mask as u64 & u64::MAX.checked_shl(minBit as u32).unwrap_or(0))
            .trailing_zeros() as usize;
        if first < 64 {
            counts[first] += 1;
        }
    }
    let mut mask = 0i64;
    for (bit, &n) in counts.iter().enumerate().skip(minBit as usize) {
        if size <= limit {
            break;
        }
        mask |= 1i64 << bit;
        size -= n;
    }
    let keep = |c: &DragstrLocusCase| c.depth > 0 && c.locus.mask & mask == 0;
    if let Some(out) = out {
        for c in &bin.cases {
            if !keep(c) {
                outputSiteDetails(out, c, "downsampled-out")?;
            }
        }
    }
    bin.cases.retain(keep);
    Ok(())
}
fn isThereEnoughCases(cases: &StratifiedDragstrLocusCases, h: &DragstrHyperParameters) -> bool {
    // Nonzero part of MINIMUM_CASES_BY_PERIOD_AND_LENGTH in GATK 4.7.0.0.
    let last = [0, 9, 5, 4, 3, 2, 2, 2, 2];
    (1..=h.maxPeriod.min(8)).all(|p| {
        let first = if p == 1 { 1 } else { 2 };
        (first..=last[p].min(h.maxRepeatLength)).all(|k| cases.get(p, k).cases.len() >= 200)
    })
}
fn traverse(args: &ParsedArguments, tmp: Option<&Path>) -> HtsResult<()> {
    let h = DragstrHyperParameters::new(args)?;
    let threads = integer(args, "threads", 0, 0, i32::MAX)? as usize;
    let parallel = threads > 1 || args.get("parallel") == Some("true");
    let threads = if threads == 0 {
        std::thread::available_parallelism()
            .map(|v| v.get())
            .unwrap_or(1)
    } else {
        threads
    };
    let shard = integer(args, "shard-size", 1000000, 100, i32::MAX)?;
    let limit = integer(args, "down-sample-size", 4096, 512, i32::MAX)? as usize;
    let [input] = args.values("input") else {
        return Err(Failure(
            69,
            "DRAGstr calibration requires one indexed input in this build.".into(),
        ));
    };
    let index = args.get("read-index");
    let reference = Path::new(args.get("reference").ok_or("Missing reference")?);
    let source = ReferenceContext::new(reference)?;
    let dictionary = source.getSequenceDictionary()?;
    let mut reader = open_reader(input, index, Some(reference), "SILENT", true)?;
    let header = reader.getFileHeader().ok_or("Missing read header")?;
    let first = sequences(dictionary)?;
    crate::sequence_dictionary_utils::validateDictionaries(
        "reference",
        &first,
        "reads",
        &sequences(header.getSequenceDictionary())?,
        true,
    )?;
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let ranges = resolveIntervals(&specs, args, dictionary)?;
    let mut samples = Vec::new();
    let mut ids = Vec::new();
    for group in header.getReadGroups() {
        ids.push(group.getId().unwrap_or("null").to_string());
        let sample = group.getSample().map(str::to_owned);
        if !samples.contains(&sample) {
            samples.push(sample);
        }
    }
    if samples.len() > 1 {
        return Err(exception(
            "org.broadinstitute.hellbender.exceptions.GATKException",
            format!(
                "the input alignment(s) have more than one sample: {}",
                samples
                    .iter()
                    .map(|s| s.as_deref().unwrap_or("null"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        ));
    }
    let mut out = args
        .get("debug-sites-output")
        .map(File::create)
        .transpose()
        .map_err(user)?
        .map(BufWriter::new);
    let table = STRTableFile::open(args.get("str-table-path").ok_or("Missing STR table")?, tmp)?;
    let compatibility = compareDictionaries(&first, &sequences(table.dictionary())?, false);
    use SequenceDictionaryCompatibility::*;
    if !matches!(
        compatibility,
        IDENTICAL | SUPERSET | NON_CANONICAL_HUMAN_ORDER | OUT_OF_ORDER
    ) {
        return Err(exception("org.broadinstitute.hellbender.exceptions.GATKException",format!("the reference and str-table sequence dictionary are incompatible: {compatibility:?}")));
    }
    let mut all = if parallel {
        let shards = shardIntervals(ranges, shard)?;
        collectCaseStatsParallel(&shards, &table, threads, input, index, reference, &h)?
    } else {
        let mut result = StratifiedDragstrLocusCases::make(h.maxPeriod, h.maxRepeatLength);
        for s in &ranges {
            streamShardCasesStats(s, &mut reader, &table, &h, &mut result)?;
        }
        result
    };
    reader.close().map_err(user)?;
    source.close()?;
    for bin in all.perPeriodAndRepeat.iter_mut().flatten() {
        let minBit = table
            .decimationTable
            .decimationBit(bin.period, bin.repeatLength);
        downSample(bin, minBit, limit, &mut out)?;
    }
    let used = all.qualifyingOnly(h.minDepth, h.minMQ, 0);
    if let Some(out) = &mut out {
        for bin in all.perPeriodAndRepeat.iter().flatten() {
            for case in &bin.cases {
                outputSiteDetails(
                    out,
                    case,
                    if case.qualifies(h.minDepth, h.minMQ, 0) {
                        "used"
                    } else {
                        "skipped"
                    },
                )?;
            }
        }
        out.flush().map_err(user)?;
    }
    let estimate = isThereEnoughCases(&used, &h) || args.get("force-estimation") == Some("true");
    let params = if estimate {
        crate::dragstr_parameters_estimator::DragstrParametersEstimator::new(&h)?.estimate(&used)?
    } else {
        DragstrParams::defaults()?
    };
    let readGroups = if ids.is_empty() {
        "<unspecified>".to_string()
    } else {
        ids.join(", ")
    };
    let sample = samples
        .first()
        .and_then(Option::as_deref)
        .unwrap_or("<unspecified>");
    crate::dragstr_param_utils_native::print(
        &params,
        Path::new(args.get("output").ok_or("Missing output")?),
        &[
            ("sample", sample),
            ("readGroups", &readGroups),
            (
                "estimatedOrDefaults",
                if estimate { "estimated" } else { "defaults" },
            ),
            ("commandLine", &getCommandLine(args)),
        ],
    )
}
pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    run_cli_with_temp(argv, FIELDS, crate::gkl_bgzf::Level::Launcher, traverse)
}
