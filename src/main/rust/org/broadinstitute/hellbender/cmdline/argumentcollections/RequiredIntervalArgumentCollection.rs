//! RequiredIntervalArgumentCollection.java. File expansion is deliberately
//! deferred until the dictionary is known. Parsing consumes the collection,
//! so there is no opportunity to append intervals after it has happened.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    interval_argument_collection_native::IntervalArgumentCollection,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{BufferedLineReader, IOUtil, Interval, Locatable},
        SAMSequenceDictionary,
    },
    tribble::{
        bed::BEDCodec, index::tabix::TabixFormat, readers::LineIterator, AbstractFeatureReader,
        AsciiFeatureCodec, FeatureCodec, IntervalList::IntervalListCodec, TribbleException,
    },
    variant::vcf::{VCFCodec, VCFHeader, VCFHeaderLineType},
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::{io, sync::Arc};

#[derive(Default)]
pub struct RequiredIntervalArgumentCollection<'a> {
    intervalStrings: Vec<&'a str>,
}

impl<'a> RequiredIntervalArgumentCollection<'a> {
    pub const INTERVALS: ArgumentSpec<'static> = ArgumentSpec::new("intervals", "L", false, true)
        .required()
        .suppress_file_expansion();

    pub fn new(args: &'a ParsedArguments) -> Self {
        let mut result = Self::default();
        for spec in args.values("intervals") {
            result.addToIntervalStrings(spec);
        }
        result
    }

    pub fn getIntervalStrings(&self) -> &[&str] {
        &self.intervalStrings
    }

    pub fn addToIntervalStrings(&mut self, newInterval: &'a str) {
        self.intervalStrings.push(newInterval);
    }

    pub fn getIntervals(
        self,
        args: &ParsedArguments,
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        if self.intervalStrings.is_empty() {
            return Err("Argument intervals was missing: Argument 'intervals' is required".into());
        }
        resolveIntervals(self.getIntervalStrings(), args, dictionary)
    }
}

pub(crate) fn resolveIntervals(
    specs: &[&str],
    args: &ParsedArguments,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Vec<SimpleInterval>> {
    collectionWithFiles(specs, args, dictionary)?.getTraversalParameters(dictionary)
}

pub(crate) fn collectionWithFiles<'a>(
    specs: &[&'a str],
    args: &'a ParsedArguments,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<IntervalArgumentCollection<'a>> {
    for (name, enumName, allowed) in [
        (
            "interval-set-rule",
            "IntervalSetRule",
            ["UNION", "INTERSECTION"],
        ),
        (
            "interval-merging-rule",
            "IntervalMergingRule",
            ["ALL", "OVERLAPPING_ONLY"],
        ),
    ] {
        if let Some(raw) = args.get(name).filter(|v| !allowed.contains(v)) {
            return Err(Failure(1, format!(
                "Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {enumName}. Allowed values are Possible values: {{{}}} ",
                allowed.join(", ")
            )));
        }
    }
    let mut collection = IntervalArgumentCollection::default();
    // IntervalUtils.loadIntervals combines the set from each occurrence
    // of -L, not each individual row of a BED, VCF or interval list.
    collection.intervalStrings = specs.to_vec();
    let excluded = args.values("exclude-intervals");
    for value in excluded {
        collection.argument("exclude-intervals", value)?;
    }
    // A single default input is a union of touching or overlapping
    // intervals. A literal dictionary sequence named "chr:start-end"
    // would take priority over parsing that range; keep the full path
    // whenever such a name could be present.
    let joinAdjacent = specs.len() == 1 && excluded.is_empty()
        && args.get("interval-padding").is_none()
        && args.get("interval-set-rule").unwrap_or("UNION") == "UNION"
        && args.get("interval-merging-rule").unwrap_or("ALL") == "ALL";
    for spec in specs
        .iter()
        .copied()
        .chain(excluded.iter().map(String::as_str))
    {
        if collection.expandedFiles.contains_key(spec) {
            continue;
        }
        let rows = expandIntervals(std::iter::once(spec), dictionary, joinAdjacent)?;
        if rows.len() != 1 || rows[0] != spec {
            collection.expandedFiles.insert(spec, rows);
        }
    }
    for name in [
        "interval-set-rule",
        "interval-merging-rule",
        "interval-padding",
        "interval-exclusion-padding",
    ] {
        if let Some(value) = args.get(name) {
            collection.argument(name, value)?;
        }
    }
    Ok(collection)
}

// FeatureDataSource disables unindexed block-compressed data even when a
// reader would allow a sequential scan. FeatureInput includes the caller tag.
pub(crate) fn checkIndex(path: &str, tag: Option<&str>, hasIndex: bool) -> HtsResult<()> {
    if !hasIndex && IOUtil::hasBlockCompressedExtension(path) {
        let spec = HtsPath::new(path).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        let file = if path.is_absolute() {
            path.to_path_buf()
        } else {
            std::env::current_dir().map_err(user)?.join(path)
        };
        let name = if let Some(tag) = tag {
            format!("{tag}:{}", file.display())
        } else {
            file.display().to_string()
        };
        return Err(user(format!(
            "An index is required but was not found for file {name}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input."
        )));
    }
    Ok(())
}

/// A coordinate-only view of an immutable VCF header. No VariantContext
/// escapes this reader, so no pending genotype parser can observe its fields.
/// The full codec still owns header parsing, line numbers and diagnostics.
#[derive(Default)]
struct VCFIntervalCodec {
    decoder: VCFCodec,
    samples: usize,
}

impl FeatureCodec for VCFIntervalCodec {
    type Record = Interval;
    type Header = Arc<VCFHeader>;
    type Source<R: io::Read> = <VCFCodec as FeatureCodec>::Source<R>;
    type IndexableSource<R: io::Read> = <VCFCodec as FeatureCodec>::IndexableSource<R>;
    fn getFeatureType(&self) -> &'static str {
        "htsjdk.samtools.util.Interval"
    }
    fn canDecode(&self, path: &str) -> bool {
        self.decoder.canDecode(path)
    }
    fn getTabixFormat(&self) -> Result<TabixFormat, TribbleException> {
        FeatureCodec::getTabixFormat(&self.decoder)
    }
}

impl VCFIntervalCodec {
    fn referenceBlock(&self, line: &str) -> Option<Interval> {
        if self.samples == 0 || line.starts_with('#') || !line.is_ascii() {
            return None;
        }
        let (contig, rest) = line.split_once('\t')?;
        let (position, rest) = rest.split_once('\t')?;
        let reference = rest.strip_prefix(".\t")?;
        if contig.is_empty() || !matches!(reference.as_bytes().first(), Some(b'A'|b'C'|b'G'|b'T'|b'N')) {
            return None;
        }
        let filter = reference[1..].strip_prefix("\t<NON_REF>\t.\t")?;
        let rest = filter.strip_prefix(".\t").or_else(|| filter.strip_prefix("PASS\t"))?;
        let (info, rest) = rest.split_once('\t')?;
        let start = position.parse::<i32>().ok()?;
        let end = if info == "." { start } else { info.strip_prefix("END=")?.parse::<i32>().ok()? };
        if start <= 0 || end < start { return None; }
        // With an already sorted header HTSJDK retains FORMAT and all
        // sample columns as lazy unparsed text. This consumer never asks
        // for a genotype. Route unusual widths through the original codec.
        let mut columns = rest.split('\t');
        if columns.next()?.is_empty() { return None; }
        for _ in 0..self.samples {
            if columns.next()?.is_empty() { return None; }
        }
        if columns.next().is_some() { return None; }
        Some(Interval::new(contig, start, end))
    }
}

impl AsciiFeatureCodec for VCFIntervalCodec {
    fn readActualHeader(&mut self, lines: &mut dyn LineIterator) -> io::Result<Option<Self::Header>> {
        let header = AsciiFeatureCodec::readActualHeader(&mut self.decoder, lines)?;
        self.samples = header.as_deref().filter(|h| {
            h.samplesWereAlreadySorted() && h.getInfoHeaderLine("END").is_some_and(|f|
                f.getType() == VCFHeaderLineType::Integer && f.isFixedCount() && f.getCount().ok() == Some(1))
        }).map_or(0, |h| h.getGenotypeSamples().len());
        Ok(header)
    }

    fn decodeLine(&mut self, line: &str) -> io::Result<Option<Interval>> {
        if let Some(interval) = self.referenceBlock(line) {
            self.decoder.advanceValidatedReference();
            return Ok(Some(interval));
        }
        Ok(self.decoder.decodeLine(line)?.map(|v| Interval::new(v.getContig(), v.getStart(), v.getEnd())))
    }
}

fn featureFileToIntervals<C: AsciiFeatureCodec>(
    spec: &str,
    codec: C,
    dictionary: &SAMSequenceDictionary,
    intervals: &mut Vec<String>,
    joinAdjacent: bool,
) -> HtsResult<()> {
    let mut reader =
        AbstractFeatureReader::getFeatureReaderWithRequirement(spec, codec, false).map_err(user)?;
    checkIndex(spec, Some(spec), reader.hasIndex().map_err(user)?)?;
    let mut pending: Option<(&str, i32, i32)> = None;
    for record in reader.iterator().map_err(user)? {
        let v = record.map_err(user)?;
        let name = v
            .getContig()
            .ok_or_else(|| user("Missing interval contig"))?;
        let Some(sequence) = dictionary.getSequence(name) else {
            return Err(user(format!(
                "Badly formed genome unclippedLoc: Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary"
            )));
        };
        let (start, end) = (v.getStart(), v.getEnd());
        // Preserve codec and contig validation on every row. Combine valid
        // runs before allocating coordinate text, which would otherwise be
        // parsed back into the same positions and immediately merged.
        // Alias, whitespace and invalid coordinates retain the original
        // conversion and deferred diagnostic order.
        let canonical = sequence.getSequenceName().filter(|&contig|
            joinAdjacent && contig == name && !name.is_empty()
            && !name.starts_with(|c: char| c <= ' ')
            && start >= 1 && end >= start
            && (sequence.getSequenceLength() == 0 || end <= sequence.getSequenceLength()));
        if let Some((previous, first, last)) = pending.as_mut() {
            if canonical == Some(*previous) && start <= last.saturating_add(1)
                && *first <= end.saturating_add(1) {
                *first = start.min(*first);
                *last = end.max(*last);
                continue;
            }
            intervals.push(format!("{previous}:{first}-{last}"));
        }
        pending = canonical.map(|contig| (contig, start, end));
        if pending.is_none() {
            intervals.push(format!("{name}:{start}-{end}"));
        }
    }
    if let Some((name, start, end)) = pending {
        intervals.push(format!("{name}:{start}-{end}"));
    }
    reader.close().map_err(user)
}

pub(crate) fn expandFile(
    spec: &str,
    dictionary: &SAMSequenceDictionary,
) -> HtsResult<Option<Vec<String>>> {
    // Avoid allocating a String or consulting the filesystem for a
    // coordinate. Reuse the ordinary loader for both -L and -XL files.
    let file = [".list", ".intervals", ".bed", ".interval_list", ".vcf",
                ".bed.gz", ".interval_list.gz", ".vcf.gz"].iter().any(|suffix| {
        spec.as_bytes()[spec.len().saturating_sub(suffix.len())..]
            .eq_ignore_ascii_case(suffix.as_bytes())
    });
    file.then(|| expandIntervals(std::iter::once(spec), dictionary, false))
        .transpose()
}

fn expandIntervals<'a>(
    specs: impl Iterator<Item = &'a str>,
    dictionary: &SAMSequenceDictionary,
    joinAdjacent: bool,
) -> HtsResult<Vec<String>> {
    let mut intervals = Vec::new();
    for spec in specs {
        if spec.contains(';') {
            return Err(Failure(1, format!(
                "Argument -L {spec} has a bad value: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead."
            )));
        }
        let lower = spec.to_ascii_lowercase();
        let name = lower.strip_suffix(".gz").unwrap_or(&lower);
        let bed = name.ends_with(".bed");
        let sam = name.ends_with(".interval_list");
        let vcf = name.ends_with(".vcf");
        let text = lower.ends_with(".list") || lower.ends_with(".intervals");
        if !(bed || sam || vcf || text) {
            intervals.push(spec.to_owned());
            continue;
        }
        let source = HtsPath::new(spec).map_err(user)?;
        let path = source.toPath().map_err(user)?;
        if !path.exists() {
            if text {
                return Err(user(format!(
                    "Couldn't read file {}. Error was: The interval file does not exist.",
                    source.getURIString()
                )));
            }
            intervals.push(spec.to_owned());
            continue;
        }
        let before = intervals.len();
        if bed {
            featureFileToIntervals(spec, BEDCodec::new(), dictionary, &mut intervals, false)?;
        } else if sam {
            featureFileToIntervals(spec, IntervalListCodec::new(), dictionary, &mut intervals, false)?;
        } else if vcf {
            let joinAdjacent = joinAdjacent && dictionary.getSequences().iter().all(|sequence|
                sequence.getSequenceName().is_none_or(|name| !name.contains(':')));
            featureFileToIntervals(spec, VCFIntervalCodec::default(), dictionary, &mut intervals, joinAdjacent)?;
        } else {
            let file = IOUtil::openFileForReading(path)
                .map_err(|_| user(format!("Error reading {}", source.getURIString())))?;
            let mut reader = BufferedLineReader::new(file);
            while let Some(line) = reader.readLine().map_err(|error| {
                let text = error.to_string();
                let reason = text.split(" (os error ").next().unwrap_or(&text);
                user(format!(
                    "File {} is malformed: Interval file could not be parsed as a GATK interval file caused by java.io.IOException: {reason}",
                    source.getURIString()
                ))
            })? {
                let trimmed = line.trim_matches(|c: char| c <= ' ');
                if !trimmed.is_empty() {
                    intervals.push(if trimmed.len() == line.len() { line } else { trimmed.to_owned() });
                }
            }
        }
        if text && intervals.len() == before {
            return Err(user(format!(
                "File {} is malformed: It contains no intervals.",
                source.getURIString()
            )));
        }
    }
    Ok(intervals)
}
