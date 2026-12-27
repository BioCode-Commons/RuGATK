//! ComposeSTRTableFile: local indexed FASTA traversal, STR sampling and ZIP output.
#![allow(non_snake_case)]
use crate::{
    buffered_reference_bases::BufferedReferenceBases,
    dragstr_locus::DragstrLocus,
    failure::{Failure, HtsResult},
    nucleotide::Nucleotide,
    queryname_sam::{getCommandLineWithSpecialArguments, run_cli_with_temp},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::resolveIntervals,
    str_decimation_table::STRDecimationTable,
    str_table_file_builder::STRTableFileBuilder,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{ffi::OsString, path::Path, process::ExitCode};
const FIELDS: &[Spec<'static>] = &[
    Spec::new("decimation", "", false, false),
    Spec::new("output", "O", false, false).required(),
    Spec::new("generate-sites-text-output", "", true, false),
    Spec::new("max-period", "", false, false),
    Spec::new("max-repeats", "", false, false),
    Spec::new("reference-sequence-buffer-size", "", false, false),
    Spec::new("intervals", "L", false, true).suppress_file_expansion(),
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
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
        "ComposeSTRTableFile",
        args,
        &[
            ("decimation", Some("DEFAULT")),
            ("output", None),
            ("generate-sites-text-output", Some("false")),
            ("max-period", Some("8")),
            ("max-repeats", Some("20")),
            ("reference-sequence-buffer-size", Some("100000")),
            ("intervals", None),
            ("exclude-intervals", None),
            ("interval-set-rule", Some("UNION")),
            ("interval-padding", Some("0")),
            ("interval-exclusion-padding", Some("0")),
            ("interval-merging-rule", Some("ALL")),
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
struct BestPeriodRepeat {
    period: usize,
    repeats: usize,
    start: i64,
    end: i64,
}
impl BestPeriodRepeat {
    fn initializeToOne(start: i64, end: i64) -> Self {
        Self {
            period: 1,
            repeats: (end - start + 1) as usize,
            start,
            end,
        }
    }
    fn updateIfBetter(&mut self, period: usize, start: i64, end: i64) {
        let repeats = (end - start + 1) as usize / period;
        if repeats > self.repeats || (repeats == self.repeats && period < self.period) {
            *self = Self {
                period,
                repeats,
                start,
                end,
            };
        }
    }
}
fn findBestPeriodRepeatCombination(
    seq: &mut BufferedReferenceBases,
    pos: i64,
    unit: &mut [u8],
) -> HtsResult<Option<BestPeriodRepeat>> {
    let n = seq.copyBytesAt(pos, unit)?;
    let base = unit[0];
    if !Nucleotide::decode(base).isStandard() {
        return Ok(None);
    }
    // Extend to both sides of the seed, past the requested interval when
    // needed. A partial unit contributes to length but not to repeat count.
    let mut start = pos;
    while start > 1 && Nucleotide::sameBytes(seq.byteAt(start - 1)?, base) {
        start -= 1;
    }
    let mut end = pos;
    while end < seq.length && Nucleotide::sameBytes(seq.byteAt(end + 1)?, base) {
        end += 1;
    }
    let mut best = BestPeriodRepeat::initializeToOne(start, end);
    for p in 2..=n {
        if !Nucleotide::decode(unit[p - 1]).isStandard() {
            break;
        }
        let mut start = pos;
        let mut cmp = p - 1;
        while start > 1 && Nucleotide::sameBytes(seq.byteAt(start - 1)?, unit[cmp]) {
            start -= 1;
            cmp = if cmp == 0 { p - 1 } else { cmp - 1 };
        }
        let mut end = pos + p as i64 - 1;
        cmp = 0;
        while end < seq.length && Nucleotide::sameBytes(seq.byteAt(end + 1)?, unit[cmp]) {
            end += 1;
            cmp += 1;
            if cmp == p {
                cmp = 0;
            }
        }
        best.updateIfBetter(p, start, end);
    }
    Ok(Some(best))
}
fn traverseInterval(
    seq: &mut BufferedReferenceBases,
    idx: i32,
    id: &str,
    mut pos: i64,
    end: i64,
    masks: &mut [Vec<i32>],
    output: &mut STRTableFileBuilder,
) -> HtsResult<()> {
    let mut unit = vec![0; masks.len() - 1];
    while pos <= end {
        if let Some(best) = findBestPeriodRepeatCombination(seq, pos, &mut unit)? {
            pos = best.end;
            let period = best.period;
            let row = &mut masks[period];
            let index = best.repeats.min(row.len() - 1);
            let mask = row[index];
            row[index] = mask.wrapping_add(1);
            if output.decimationTable.decimate(mask, period, best.repeats) {
                output.decimate(period, best.repeats);
            } else {
                let site = DragstrLocus::make(
                    idx,
                    best.start,
                    period as u8,
                    (best.end - best.start + 1) as i16,
                    i64::from(mask),
                )?;
                output.emit(&site, id).map_err(user)?;
            }
        }
        pos += 1;
    }
    Ok(())
}
fn traverse(args: &ParsedArguments, tmp: Option<&Path>) -> HtsResult<()> {
    let integer = |name: &str, default: i32, lo: i32, hi: i32| -> HtsResult<i32> {
        let Some(raw) = args.get(name) else {
            return Ok(default);
        };
        let value = crate::apply_bqsr_unique_arguments::integer(name, raw)?;
        if (lo..=hi).contains(&value) {
            return Ok(value);
        }
        Err(Failure(
            1,
            format!("Argument {name} has a bad value: {value}. allowed range [{lo}, {hi}]."),
        ))
    };
    let maxPeriod = integer("max-period", 8, 1, 20)? as usize;
    let maxRepeat = integer("max-repeats", 20, 1, 100)? as usize;
    let size = integer("reference-sequence-buffer-size", 100000, 1024, 100000000)?;
    let table = STRDecimationTable::new(args.get("decimation").unwrap_or("DEFAULT"))?;
    let text = args.get("generate-sites-text-output") == Some("true");
    let reference =
        HtsPath::new(args.get("reference").ok_or("Missing reference")?).map_err(user)?;
    let mut source = ReferenceContext::new(reference.toPath().map_err(user)?)?;
    let dictionary = source.getSequenceDictionary()?;
    let specs = args
        .values("intervals")
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    let ranges = resolveIntervals(&specs, args, dictionary)?;
    let mut output =
        STRTableFileBuilder::newInstance(dictionary, table, text, maxPeriod, maxRepeat, tmp)
            .map_err(user)?;
    // Input ranges arrive in dictionary order. ComposeSTRTableFile applies
    // a second ALL merge, even if the caller requested OVERLAPPING_ONLY.
    let mut regions = ranges.iter().peekable();
    while let Some(range) = regions.peek() {
        let id = range.getContig();
        let record = source
            .getSequenceDictionary()?
            .getSequence(id)
            .ok_or("Missing reference contig")?;
        let idx = record.getSequenceIndex();
        let length = record.getSequenceLength();
        let mut seq = BufferedReferenceBases::of(&mut source, id, length, size);
        let mut masks = vec![vec![idx; maxRepeat + 1]; maxPeriod + 1];
        while let Some(range) = regions.next_if(|r| r.getContig() == id) {
            let start = i64::from(range.getStart());
            let mut end = i64::from(range.getEnd());
            while let Some(next) =
                regions.next_if(|r| r.getContig() == id && i64::from(r.getStart()) <= end + 1)
            {
                end = end.max(i64::from(next.getEnd()));
            }
            traverseInterval(&mut seq, idx, id, start, end, &mut masks, &mut output)?;
        }
    }
    output.store(
        args.get("output").ok_or("Missing output")?,
        &getCommandLine(args),
    )?;
    source.close()
}
pub(crate) fn run_os(argv: &[OsString]) -> ExitCode {
    run_cli_with_temp(argv, FIELDS, crate::gkl_bgzf::Level::Launcher, traverse)
}
