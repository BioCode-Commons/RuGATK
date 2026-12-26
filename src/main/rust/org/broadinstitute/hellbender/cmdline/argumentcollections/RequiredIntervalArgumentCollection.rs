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
        util::{IOUtil, Locatable},
        SAMSequenceDictionary,
    },
    tribble::{
        bed::BEDCodec, AbstractFeatureReader, AsciiFeatureCodec, IntervalList::IntervalListCodec,
    },
    variant::vcf::VCFCodec,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::io::{BufRead, BufReader};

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
    for spec in specs
        .iter()
        .copied()
        .chain(excluded.iter().map(String::as_str))
    {
        if collection.expandedFiles.contains_key(spec) {
            continue;
        }
        let rows = expandIntervals(std::iter::once(spec), dictionary)?;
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

fn featureFileToIntervals<C: AsciiFeatureCodec>(
    spec: &str,
    codec: C,
    dictionary: &SAMSequenceDictionary,
    intervals: &mut Vec<String>,
) -> HtsResult<()> {
    let mut reader =
        AbstractFeatureReader::getFeatureReaderWithRequirement(spec, codec, false).map_err(user)?;
    checkIndex(spec, Some(spec), reader.hasIndex().map_err(user)?)?;
    for record in reader.iterator().map_err(user)? {
        let v = record.map_err(user)?;
        let name = v
            .getContig()
            .ok_or_else(|| user("Missing interval contig"))?;
        if dictionary.getSequence(name).is_none() {
            return Err(user(format!(
                "Badly formed genome unclippedLoc: Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary"
            )));
        }
        intervals.push(format!("{name}:{}-{}", v.getStart(), v.getEnd()));
    }
    reader.close().map_err(user)
}

fn expandIntervals<'a>(
    specs: impl Iterator<Item = &'a str>,
    dictionary: &SAMSequenceDictionary,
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
            featureFileToIntervals(spec, BEDCodec::new(), dictionary, &mut intervals)?;
        } else if sam {
            featureFileToIntervals(spec, IntervalListCodec::new(), dictionary, &mut intervals)?;
        } else if vcf {
            featureFileToIntervals(spec, VCFCodec::new(), dictionary, &mut intervals)?;
        } else {
            for line in BufReader::new(IOUtil::openFileForReading(path).map_err(user)?).lines() {
                let line = line.map_err(user)?;
                let line = line.trim_matches(|c: char| c <= ' ');
                if !line.is_empty() {
                    intervals.push(line.to_string());
                }
            }
        }
        if text && intervals.len() == before {
            return Err(user(format!(
                "The interval file {spec} contains no intervals."
            )));
        }
    }
    Ok(intervals)
}
