//! AnnotateIntervals.java — indexed local FASTA and BED tracks, without a JVM.
#![allow(non_snake_case)]
use crate::{
    annotated_interval::AnnotatedInterval,
    annotated_interval_collection::AnnotatedIntervalCollection,
    annotation_key::AnnotationKey,
    annotation_map::{AnnotationMap, AnnotationValue},
    copy_number_annotations::{GC_CONTENT, MAPPABILITY, SEGMENTAL_DUPLICATION_CONTENT},
    copy_number_argument_validation_utils::{
        illegalArgument, integer, validateIntervalArgumentCollection, validateOutputFiles,
    },
    failure::{Failure, HtsResult},
    gatk_tool_native::sequences,
    nucleotide::{Counter, Nucleotide},
    reference_context_native::ReferenceContext,
    required_interval_argument_collection::{checkIndex, RequiredIntervalArgumentCollection},
    sequence_dictionary_utils::validateDictionaries,
    simple_interval::SimpleInterval,
    simple_locatable_metadata::SimpleLocatableMetadata,
    variant_walker::native::{report, user},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{CoordMath, Locatable},
        SAMSequenceDictionary,
    },
    tribble::{
        bed::{BEDCodec, BEDFeature, FullBEDFeature},
        index::{Index, IndexFactory},
        AbstractFeatureReader, FeatureCodec, FeatureReader, Tribble,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{collections::VecDeque, ffi::OsStr, path::Path, process::ExitCode};

const DEFAULT_FEATURE_QUERY_LOOKAHEAD_IN_BP: i32 = 1_000_000;
pub const MAPPABILITY_TRACK_PATH_LONG_NAME: &str = "mappability-track";
pub const SEGMENTAL_DUPLICATION_TRACK_PATH_LONG_NAME: &str = "segmental-duplication-track";
pub const FEATURE_QUERY_LOOKAHEAD: &str = "feature-query-lookahead";

const FIELDS: &[Spec<'static>] = &[
    Spec::new("output", "O", false, false).required(),
    Spec::new(MAPPABILITY_TRACK_PATH_LONG_NAME, "", false, false).taggable(),
    Spec::new(SEGMENTAL_DUPLICATION_TRACK_PATH_LONG_NAME, "", false, false).taggable(),
    Spec::new(FEATURE_QUERY_LOOKAHEAD, "", false, false),
    RequiredIntervalArgumentCollection::INTERVALS,
    Spec::new("exclude-intervals", "XL", false, true).suppress_file_expansion(),
    Spec::new("interval-set-rule", "isr", false, false),
    Spec::new("interval-merging-rule", "imr", false, false),
    Spec::new("interval-padding", "ip", false, false),
    Spec::new("interval-exclusion-padding", "ixp", false, false),
    Spec::new("reference", "R", false, false)
        .required()
        .taggable(),
    Spec::new("QUIET", "", true, false),
    Spec::new("verbosity", "", false, false),
];

trait IntervalAnnotator {
    fn getAnnotationKey(&self) -> AnnotationKey;
    fn apply(
        &mut self,
        interval: &SimpleInterval,
        reference: &mut ReferenceContext,
    ) -> HtsResult<f64>;

    fn applyAndValidate(
        &mut self,
        interval: &SimpleInterval,
        reference: &mut ReferenceContext,
    ) -> HtsResult<(AnnotationKey, AnnotationValue)> {
        let key = self.getAnnotationKey();
        let value = key.validate(AnnotationValue::Double(self.apply(interval, reference)?))?;
        Ok((key, value))
    }

    fn close(&mut self) -> HtsResult<()> {
        Ok(())
    }
}

struct GCContentAnnotator;

impl IntervalAnnotator for GCContentAnnotator {
    fn getAnnotationKey(&self) -> AnnotationKey {
        GC_CONTENT
    }

    fn apply(
        &mut self,
        interval: &SimpleInterval,
        reference: &mut ReferenceContext,
    ) -> HtsResult<f64> {
        let mut counter = Counter::new();
        let mut start = i64::from(interval.getStart());
        let end = i64::from(interval.getEnd());
        while start <= end {
            let bases = reference.sequentialBases(interval.getContig(), start, end)?;
            counter.addAll(Some(bases))?;
            start += bases.len() as i64;
        }
        let gcCount = counter.get(Some(Nucleotide::C))? + counter.get(Some(Nucleotide::G))?;
        let atCount = counter.get(Some(Nucleotide::A))? + counter.get(Some(Nucleotide::T))?;
        let totalCount = gcCount + atCount;
        Ok(if totalCount == 0 {
            f64::NAN
        } else {
            gcCount as f64 / totalCount as f64
        })
    }
}

struct BEDLengthWeightedAnnotator {
    key: AnnotationKey,
    trackPath: String,
    reader: Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>,
    lookahead: i32,
    contig: String,
    cacheEnd: i32,
    cache: VecDeque<FullBEDFeature>,
}

impl BEDLengthWeightedAnnotator {
    fn new(key: AnnotationKey, path: &str, tag: Option<&str>, lookahead: i32) -> HtsResult<Self> {
        let spec = HtsPath::new(path).map_err(user)?;
        if !spec.toPath().map_err(user)?.exists() {
            return Err(user(format!(
                "Couldn't read file {}. Error was: It doesn't exist.",
                spec.getURIString()
            )));
        }
        let codec = BEDCodec::new();
        if !codec.canDecode(path) {
            if path.trim_end_matches(".gz").ends_with(".vcf") {
                return Err(user(format!(
                    "File {} is of the wrong type. It should contain Features of type BEDFeature, but instead contains Features of type(s): [VariantContext]",
                    spec.getURIString()
                )));
            }
            return Err(user(format!("Expected an indexed BED file for {path}.")));
        }
        let mut reader = AbstractFeatureReader::getFeatureReaderWithRequirement(path, codec, false)
            .map_err(user)?;
        checkIndex(path, tag, reader.hasIndex().map_err(user)?)?;
        Ok(Self {
            key,
            trackPath: path.to_string(),
            reader,
            lookahead,
            contig: String::new(),
            cacheEnd: 0,
            cache: VecDeque::new(),
        })
    }

    fn checkForOverlaps(&mut self, dictionary: &SAMSequenceDictionary) -> HtsResult<()> {
        if self.lookahead < 0 {
            return Err(illegalArgument("Query lookahead bases must be >= 0"));
        }
        if self.reader.hasIndex().map_err(user)? {
            // IndexUtils creates dictionaries in index order. The Tabix
            // reader's own sequence-name set does not preserve that order.
            let tabix = if AbstractFeatureReader::isTabix(&self.trackPath, None).map_err(user)? {
                Some(
                    IndexFactory::loadIndex(&Tribble::tabixIndexFile(&self.trackPath))
                        .map_err(user)?,
                )
            } else {
                None
            };
            let names = match tabix.as_ref() {
                Some(index) => index.getSequenceNames(),
                None => self.reader.getSequenceNames().map_err(user)?,
            };
            let names: Vec<_> = names.into_iter().map(|s| (s.to_owned(), 0)).collect();
            if !names.is_empty() {
                validateDictionaries(
                    "reference",
                    &sequences(dictionary)?,
                    "features",
                    &names,
                    false,
                )?;
            }
        }
        // BED readers return file order. The previous end is sufficient for
        // nonoverlap detection within each sorted, indexed contig.
        let mut previous = String::new();
        let mut end = 0;
        for feature in self.reader.iterator().map_err(user)? {
            let feature = feature.map_err(user)?;
            let name = feature
                .getContig()
                .ok_or_else(|| user("Missing feature contig"))?;
            if dictionary.getSequence(name).is_none() {
                return Err(user(format!(
                    "Badly formed genome unclippedLoc: Contig {name} given as location, but this contig isn't present in the Fasta sequence dictionary"
                )));
            }
            if previous == name && feature.getStart() <= end {
                return Err(user(format!(
                    "Bad input: Feature track {} contains overlapping intervals; these should be merged.", self.trackPath
                )));
            }
            if previous != name {
                previous.clear();
                previous.push_str(name);
            }
            end = feature.getEnd();
        }
        Ok(())
    }

    fn getValues(&mut self, interval: &SimpleInterval) -> HtsResult<()> {
        let name = interval.getContig();
        if self.contig != name || self.cacheEnd < interval.getEnd() {
            if !self.reader.isQueryable().map_err(user)? {
                return Err(user(format!(
                    "Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",
                    self.trackPath
                )));
            }
            self.contig.clear();
            self.contig.push_str(name);
            self.cacheEnd = interval.getEnd().saturating_add(self.lookahead);
            self.cache.clear();
            for feature in self
                .reader
                .query(name, interval.getStart(), self.cacheEnd)
                .map_err(user)?
            {
                self.cache.push_back(feature.map_err(user)?);
            }
        }
        while self
            .cache
            .front()
            .is_some_and(|v| v.getEnd() < interval.getStart())
        {
            self.cache.pop_front();
        }
        Ok(())
    }
}

impl IntervalAnnotator for BEDLengthWeightedAnnotator {
    fn getAnnotationKey(&self) -> AnnotationKey {
        self.key
    }

    fn apply(
        &mut self,
        interval: &SimpleInterval,
        _reference: &mut ReferenceContext,
    ) -> HtsResult<f64> {
        self.getValues(interval)?;
        let mut lengthWeightedSum = 0.0;
        for feature in self
            .cache
            .iter()
            .take_while(|v| v.getStart() <= interval.getEnd())
        {
            let scoreOrNaN = f64::from(feature.getScore());
            let score = if scoreOrNaN.is_nan() { 1.0 } else { scoreOrNaN };
            // AnnotateIntervals.java subtracts one from BEDFeature.getEnd()
            // even after BEDCodec's start offset has already been applied.
            let overlap = CoordMath::getOverlap(
                feature.getStart(),
                feature.getEnd() - 1,
                interval.getStart(),
                interval.getEnd(),
            );
            lengthWeightedSum += score * f64::from(overlap);
        }
        Ok(lengthWeightedSum / f64::from(interval.size()))
    }

    fn close(&mut self) -> HtsResult<()> {
        self.reader.close().map_err(user)
    }
}

struct AnnotateIntervals<'a> {
    outputAnnotatedIntervalsFile: &'a Path,
    reference: ReferenceContext,
    intervals: Vec<SimpleInterval>,
    annotators: Vec<Box<dyn IntervalAnnotator>>,
}

impl<'a> AnnotateIntervals<'a> {
    fn onTraversalStart(args: &'a ParsedArguments) -> HtsResult<Self> {
        let output = Path::new(
            args.get("output")
                .ok_or("Argument output was missing: Argument 'output' is required")?,
        );
        let lookahead = integer(
            args,
            FEATURE_QUERY_LOOKAHEAD,
            DEFAULT_FEATURE_QUERY_LOOKAHEAD_IN_BP,
        )?;
        let padding = integer(args, "interval-padding", 0)?;
        let exclusion = integer(args, "interval-exclusion-padding", 0)?;
        let path = HtsPath::new(
            args.get("reference")
                .ok_or("Argument reference was missing: Argument 'reference' is required")?,
        )
        .map_err(user)?;
        let reference = ReferenceContext::new(path.toPath().map_err(user)?)?;
        let dictionary = reference.getSequenceDictionary()?;
        let mut features = Vec::new();
        for (arg, key) in [
            (MAPPABILITY_TRACK_PATH_LONG_NAME, MAPPABILITY),
            (
                SEGMENTAL_DUPLICATION_TRACK_PATH_LONG_NAME,
                SEGMENTAL_DUPLICATION_CONTENT,
            ),
        ] {
            if let Some(track) = args.get(arg) {
                let tag = args.tags(arg).first().and_then(Option::as_deref);
                features.push(BEDLengthWeightedAnnotator::new(key, track, tag, lookahead)?);
            }
        }
        let intervals =
            RequiredIntervalArgumentCollection::new(args).getIntervals(args, dictionary)?;
        validateIntervalArgumentCollection(
            args.get("interval-set-rule").unwrap_or("UNION"),
            exclusion,
            padding,
            args.get("interval-merging-rule").unwrap_or("ALL"),
        )?;
        validateOutputFiles(&[output])?;
        let mut annotators: Vec<Box<dyn IntervalAnnotator>> = vec![Box::new(GCContentAnnotator)];
        for mut feature in features {
            feature.checkForOverlaps(dictionary)?;
            annotators.push(Box::new(feature));
        }
        Ok(Self {
            outputAnnotatedIntervalsFile: output,
            reference,
            intervals,
            annotators,
        })
    }

    fn traverse(&mut self) -> HtsResult<AnnotatedIntervalCollection> {
        let mut records = Vec::with_capacity(self.intervals.len());
        for interval in self.intervals.drain(..) {
            if interval.size() == 0 {
                return Err(user(format!(
                    "Bad input: Interval cannot have zero length: {interval}"
                )));
            }
            let annotations = self
                .annotators
                .iter_mut()
                .map(|a| a.applyAndValidate(&interval, &mut self.reference))
                .collect::<HtsResult<Vec<_>>>()?;
            records.push(AnnotatedInterval::new(
                interval,
                AnnotationMap::new(annotations)?,
            ));
        }
        let metadata =
            SimpleLocatableMetadata::new(self.reference.getSequenceDictionary()?.clone());
        AnnotatedIntervalCollection::new(metadata, records)
    }

    fn onTraversalSuccess(
        mut self,
        annotatedIntervals: AnnotatedIntervalCollection,
    ) -> HtsResult<()> {
        self.reference.close()?;
        for annotator in &mut self.annotators {
            annotator.close()?;
        }
        annotatedIntervals.write(self.outputAnnotatedIntervalsFile)
    }
}

fn instanceMain(args: &[impl AsRef<OsStr>]) -> HtsResult<()> {
    let raw = args
        .iter()
        .map(|arg| {
            arg.as_ref()
                .to_str()
                .map(str::to_owned)
                .ok_or("Invalid UTF-8 argument")
        })
        .collect::<Result<Vec<_>, _>>()?;
    let parsed = CommandLineArgumentParser::new(FIELDS)
        .parseArguments(&raw)
        .map_err(|e| Failure(1, e.message))?;
    let mut tool = AnnotateIntervals::onTraversalStart(&parsed)?;
    let annotated = tool.traverse()?;
    tool.onTraversalSuccess(annotated)
}

pub fn run_os(args: &[impl AsRef<OsStr>]) -> ExitCode {
    report(instanceMain(args))
}
