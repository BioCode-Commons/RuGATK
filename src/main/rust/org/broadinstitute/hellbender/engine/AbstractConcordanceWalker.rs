//! GATK 4.7.0.0 AbstractConcordanceWalker.java.
//! The truth dictionary determines both contig ordering and interval bounds.
#![allow(non_snake_case)]
use crate::{
    concordance_state::ConcordanceState::{self, *},
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
    variant_walker::native::{cursor, intervals, open, overlaps_previous, user, Cursor},
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::VariantContextComparator,
    vcf::{VCFHeader, VCFStreamRecord},
};
use std::{cmp::Ordering, collections::BTreeMap, ffi::OsStr, path::Path};

pub(crate) struct TruthVersusEval<'a> {
    pub truth: Option<&'a VCFStreamRecord>,
    pub eval: Option<&'a VCFStreamRecord>,
    pub state: ConcordanceState,
}

impl<'a> TruthVersusEval<'a> {
    pub fn getTruthIfPresentElseEval(&self) -> &'a VCFStreamRecord {
        self.truth
            .or(self.eval)
            .expect("a concordance event has at least one record")
    }
}

fn isFiltered(record: &VCFStreamRecord) -> bool {
    // The stream codec only retains reference blocks with FILTER "." or PASS.
    matches!(record, VCFStreamRecord::Parsed(vc) if vc.isFiltered())
}

fn advance(
    reader: &mut Cursor<'_>,
    previous: Option<&SimpleInterval>,
    mut prepare: impl FnMut(VCFStreamRecord) -> HtsResult<Option<VCFStreamRecord>>,
) -> HtsResult<Option<VCFStreamRecord>> {
    for record in reader {
        let vc = record.map_err(user)?;
        if !overlaps_previous(previous, &vc) {
            if let Some(vc) = prepare(vc)? {
                return Ok(Some(vc));
            }
        }
    }
    Ok(None)
}

pub(crate) trait AbstractConcordanceWalker {
    fn onTraversalStart(
        &mut self,
        truthHeader: &VCFHeader,
        evalHeader: &VCFHeader,
    ) -> HtsResult<()>;

    fn makeTruthVariantFilter(vc: &VCFStreamRecord) -> bool {
        !isFiltered(vc)
    }

    fn makeEvalVariantFilter(_: &VCFStreamRecord) -> bool {
        true
    }

    /// A walker that inspects genotypes must be able to expand compressed
    /// reference blocks and surface decode failures before the merge.
    fn prepareVariant(
        &mut self,
        vc: VCFStreamRecord,
        truth: bool,
    ) -> HtsResult<Option<VCFStreamRecord>> {
        let accept = if truth {
            Self::makeTruthVariantFilter(&vc)
        } else {
            Self::makeEvalVariantFilter(&vc)
        };
        Ok(accept.then_some(vc))
    }

    fn areVariantsAtSameLocusConcordant(
        truth: &VCFStreamRecord,
        eval: &VCFStreamRecord,
    ) -> HtsResult<bool>;
    fn apply(&mut self, event: TruthVersusEval<'_>) -> HtsResult<()>;

    /// The merge discards this evaluation record once the event is consumed.
    /// Walkers that queue calls may take it directly. All other walkers keep
    /// the same borrowed interface, including the dual-record filter cases.
    fn applyWithOwnedEval(
        &mut self,
        truth: Option<&VCFStreamRecord>,
        eval: VCFStreamRecord,
        state: ConcordanceState,
    ) -> HtsResult<()> {
        self.apply(TruthVersusEval {
            truth,
            eval: Some(&eval),
            state,
        })
    }

    fn traverse(&mut self, truth: &str, eval: &str, specs: &[&str]) -> HtsResult<()> {
        if !Path::new(truth).exists() {
            return Err(Failure(3, format!(
                "java.lang.IllegalArgumentException: Truth variants file {truth} does not exist or is not readable.\nRust source: {}:{}:{}",
                file!(), line!(), column!()
            )));
        }
        let mut truth = open(truth, !specs.is_empty())?;
        let mut eval = open(eval, !specs.is_empty())?;
        let dictionary = truth
            .getHeader()
            .getSequenceDictionary()
            .map_err(user)?
            .ok_or_else(|| user("Truth variants have no sequence dictionary"))?;
        let comparator = VariantContextComparator::fromDictionary(&dictionary).map_err(user)?;
        let ranges = intervals(truth.getHeader(), specs)?;
        self.onTraversalStart(truth.getHeader(), eval.getHeader())?;
        let mut previous = None;
        for i in 0..ranges.len().max(1) {
            self.concordanceIterator(
                &comparator,
                cursor(&mut truth, ranges.get(i))?,
                cursor(&mut eval, ranges.get(i))?,
                previous,
            )?;
            previous = ranges.get(i);
        }
        truth.close().map_err(user)?;
        eval.close().map_err(user)
    }

    fn concordanceIterator(
        &mut self,
        comparator: &VariantContextComparator,
        mut truth: Cursor<'_>,
        mut eval: Cursor<'_>,
        previous: Option<&SimpleInterval>,
    ) -> HtsResult<()> {
        let mut t = advance(&mut truth, previous, |vc| self.prepareVariant(vc, true))?;
        let mut e = advance(&mut eval, previous, |vc| self.prepareVariant(vc, false))?;
        loop {
            // A same-locus mismatch consumes only truth. The next truth
            // record may still be concordant with this evaluation record.
            let state = match (&t, &e) {
                (None, None) => break,
                (Some(_), None) => FALSE_NEGATIVE,
                (None, Some(b)) => nextEvalOnlyVariant(b),
                (Some(a), Some(b)) => match comparator.compare(a, b).map_err(user)?.cmp(&0) {
                    Ordering::Less => FALSE_NEGATIVE,
                    Ordering::Greater => nextEvalOnlyVariant(b),
                    Ordering::Equal if isFiltered(b) => FILTERED_FALSE_NEGATIVE,
                    Ordering::Equal if Self::areVariantsAtSameLocusConcordant(a, b)? => {
                        TRUE_POSITIVE
                    }
                    Ordering::Equal => FALSE_NEGATIVE,
                },
            };
            let take_truth = !matches!(state, FALSE_POSITIVE | FILTERED_TRUE_NEGATIVE);
            let take_eval = state != FALSE_NEGATIVE;
            let selected = t.as_ref().filter(|_| take_truth);
            if take_eval {
                self.applyWithOwnedEval(selected, e.take().expect("evaluation event"), state)?;
            } else {
                // A same-locus mismatch must leave e untouched.
                self.apply(TruthVersusEval {
                    truth: selected,
                    eval: None,
                    state,
                })?;
            }
            if take_truth {
                t = advance(&mut truth, previous, |vc| self.prepareVariant(vc, true))?;
            }
            if take_eval {
                e = advance(&mut eval, previous, |vc| self.prepareVariant(vc, false))?;
            }
        }
        Ok(())
    }
}

fn nextEvalOnlyVariant(vc: &VCFStreamRecord) -> ConcordanceState {
    if isFiltered(vc) {
        FILTERED_TRUE_NEGATIVE
    } else {
        FALSE_POSITIVE
    }
}

/// Walkers consuming full genotypes use the ordinary Tribble decoder even
/// for a text reference block. Other walkers keep the projected stream.
#[cfg(feature = "jvm-free")]
pub(crate) mod full_records {
    use super::*;
    use crate::{
        index_utils_native::createSequenceDictionaryFromFeatureIndex,
        reference_context_native::ReferenceContext,
        required_interval_argument_collection::{checkIndex, collectionWithFiles},
        variant_walker_base_native::internal,
    };
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::SAMSequenceDictionary,
        variant::vcf::{VCFFileReader, VCFReader, VCFStreamCursor},
    };
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

    pub(crate) struct ConcordanceInputs {
        reference: Option<ReferenceContext>,
        truth: VCFFileReader,
        eval: VCFFileReader,
        ranges: Vec<SimpleInterval>,
        comparator: VariantContextComparator,
        pub(crate) dict: Option<SAMSequenceDictionary>,
    }

    // AbstractConcordanceWalker.initializeTruthVariantsIfNecessary calls
    // BucketUtils.fileExists on the raw String before creating a FeatureInput.
    // FileInputStream uses that literal local path, even for a file: URI.
    // A successful EOF is enough. For compressed files probe the decoded byte.
    fn readTruthByte(name: &str) -> std::io::Result<()> {
        use ruhtsjdk::htsjdk::samtools::{
            cram::io::CRAMByteReader,
            util::{BlockCompressedInputStream, IOUtil},
        };
        use std::io::{BufRead, BufReader, Read};

        let mut file = std::fs::File::open(name)?;
        let mut byte = [0];
        if !IOUtil::hasBlockCompressedExtension(name) {
            return file.read(&mut byte).map(|_| ());
        }
        let mut input = BufReader::new(file);
        if BlockCompressedInputStream::isValidFile(&mut CRAMByteReader::new(input.fill_buf()?))? {
            BlockCompressedInputStream::withBuffering(input, false).read().map(|_| ())
        } else {
            rupicard_zlib::gzip_input::GzipReader::new(input, 512)?.read(&mut byte).map(|_| ())
        }
    }

    fn source(name: &str, tag: &str) -> HtsResult<(VCFFileReader, bool, HtsPath)> {
        if tag == "truth" && !name.starts_with("gs://") && !name.starts_with("hdfs://")
            && readTruthByte(name).is_err()
        {
            return Err(internal(format!(
                "java.lang.IllegalArgumentException: Truth variants file {name} does not exist or is not readable."
            )));
        }
        let input = HtsPath::new(name).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        if tag != "truth" && !path.try_exists().map_err(user)? {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", input.getURI())));
        }
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
        let indexed = reader.isQueryable().map_err(user)?;
        checkIndex(name, Some(tag), indexed)?;
        Ok((reader, indexed, input))
    }

    fn records<'a>(
        reader: &'a mut VCFFileReader, range: Option<&SimpleInterval>,
    ) -> HtsResult<Cursor<'a>> {
        let iter = match range {
            Some(i) => reader.query(i.getContig(), i.getStart(), i.getEnd()),
            None => reader.iterator(),
        }.map_err(user)?;
        // This cursor arm wraps a complete VariantContext, for VCF as well as BCF.
        Ok(VCFStreamCursor::Binary(iter))
    }

    impl ConcordanceInputs {
        pub(crate) fn onStartup(args: &ParsedArguments<'_>) -> HtsResult<Self> {
            // Barclay converts scalar arguments even if no interval was supplied.
            for key in ["interval-padding", "interval-exclusion-padding"] {
                crate::copy_number_argument_validation_utils::integer(args, key, 0)?;
            }
            // GATKTool initializes -R before opening the truth set. The
            // concordance walker still takes its dictionary only from truth.
            let reference = args.get("reference")
                .filter(|s| *s != "null" || args.tags("reference").first().is_some_and(Option::is_some))
                .map(|raw| {
                    let path = HtsPath::new(raw).map_err(user)?;
                    ReferenceContext::new(path.toPath().map_err(user)?)
                })
                .transpose()?;
            let truthName = args.get("truth").ok_or("Argument truth was missing")?;
            let evalName = args.get("evaluation").ok_or("Argument evaluation was missing")?;
            let (truth, truthIndexed, path) = source(truthName, "truth")?;
            let mut dict = truth.getHeader().getSequenceDictionary().map_err(user)?;
            if dict.as_ref().is_none_or(|d| d.getSequences().is_empty()) {
                dict = if truthIndexed {
                    createSequenceDictionaryFromFeatureIndex(
                        path.toPath().map_err(user)?, path.getURIString(),
                    )?
                } else { None };
            }
            let specs: Vec<_> = args.values("intervals").iter().map(String::as_str).collect();
            let limited = !specs.is_empty() || !args.values("exclude-intervals").is_empty();
            if limited && dict.is_none() {
                return Err(user(concat!(
                    "We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  ",
                    "Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs ",
                    "for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary ",
                    "via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf."
                )));
            }
            let ranges = if let Some(d) = dict.as_ref() {
                let collection = collectionWithFiles(&specs, args, d)?;
                // With no traversal bounds, keep a single sequential pass.
                // An explicit whole-dictionary query would require an index.
                if limited { collection.getTraversalParameters(d)? } else { Vec::new() }
            } else { Vec::new() };
            let (eval, evalIndexed, _) = source(evalName, "eval")?;
            if !ranges.is_empty() {
                for (name, indexed) in [(truthName, truthIndexed), (evalName, evalIndexed)] {
                    if !indexed {
                        return Err(user(format!(
                            "Input {name} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile"
                        )));
                    }
                }
            }
            let comparator = VariantContextComparator::fromDictionary(
                dict.as_ref().ok_or_else(|| internal("java.lang.NullPointerException: No truth sequence dictionary"))?
            ).map_err(internal)?;
            Ok(Self { reference, truth, eval, ranges, comparator, dict })
        }

        pub(crate) fn traverse(&mut self, walker: &mut impl AbstractConcordanceWalker) -> HtsResult<()> {
            walker.onTraversalStart(self.truth.getHeader(), self.eval.getHeader())?;
            let mut previous = None;
            for i in 0..self.ranges.len().max(1) {
                let range = self.ranges.get(i);
                walker.concordanceIterator(
                    &self.comparator, records(&mut self.truth, range)?,
                    records(&mut self.eval, range)?, previous,
                )?;
                previous = range;
            }
            Ok(())
        }

        pub(crate) fn onShutdown(&mut self) -> HtsResult<()> {
            let reference = self.reference.take().map(ReferenceContext::close).transpose();
            let truth = self.truth.close().map_err(user);
            let eval = self.eval.close().map_err(user);
            reference.and(truth).and(eval)
        }
    }
}

/// Barclay appends the explicit options in declaration order, followed by
/// any default values. The VCF and MetricsFile writers both serialize them.
pub(crate) fn appendWalkerArguments(
    mut command: String,
    args: &[impl AsRef<OsStr>],
    parameters: &mut BTreeMap<&'static str, String>,
) -> String {
    // The common walker consumes these two Barclay controls. Recover
    // their explicit values for header serialization only.
    let mut words = args.iter().filter_map(|s| s.as_ref().to_str());
    while let Some(word) = words.next() {
        let (name, value) = match word.split_once('=') {
            Some(pair) => pair,
            None => (word, words.next().unwrap_or_default()),
        };
        match name.trim_start_matches('-') {
            "verbosity" => {
                parameters.insert("verbosity", value.to_owned());
            }
            "QUIET" => {
                parameters.insert("QUIET", value.to_owned());
            }
            _ => {}
        }
    }
    let mut defaults = String::new();
    let append = |dst: &mut String, name: &str, value: &str| {
        dst.push_str(" --");
        dst.push_str(name);
        dst.push(' ');
        dst.push_str(value);
    };
    for (key, default) in [
        ("interval-set-rule", "UNION"),
        ("interval-padding", "0"),
        ("interval-exclusion-padding", "0"),
        ("interval-merging-rule", "ALL"),
        ("read-validation-stringency", "SILENT"),
        ("seconds-between-progress-updates", "10.0"),
        ("disable-sequence-dictionary-validation", "false"),
        ("create-output-bam-index", "true"),
        ("create-output-bam-md5", "false"),
        ("output-cram-version", "3.1"),
        ("create-output-variant-index", "true"),
        ("create-output-variant-md5", "false"),
        ("max-variants-per-shard", "0"),
        ("lenient", "false"),
        ("add-output-sam-program-record", "true"),
        ("add-output-vcf-command-line", "true"),
        ("cloud-prefetch-buffer", "40"),
        ("cloud-index-prefetch-buffer", "-1"),
        ("disable-bam-index-caching", "false"),
        ("sites-only-vcf-output", "false"),
        ("verbosity", "INFO"),
        ("QUIET", "false"),
        ("help", "false"),
        ("version", "false"),
        ("showHidden", "false"),
        ("use-jdk-deflater", "false"),
        ("use-jdk-inflater", "false"),
        ("gcs-max-retries", "20"),
        ("gcs-project-for-requester-pays", ""),
        ("disable-tool-default-read-filters", "false"),
    ] {
        match parameters.get(key) {
            Some(value) => append(&mut command, key, value),
            None => append(&mut defaults, key, default),
        }
    }
    command.push_str(&defaults);
    command
}

pub(crate) fn getDateTimeForDisplay() -> HtsResult<String> {
    let date = rupicard_jdk::java::util::date::now_string();
    let parts: Vec<_> = date.split_ascii_whitespace().collect();
    let bad = || Failure(3, "Invalid JDK system date".to_owned());
    let [_, month, day, clock, zone, year] = parts.as_slice() else {
        return Err(bad());
    };
    let month = [
        "January",
        "February",
        "March",
        "April",
        "May",
        "June",
        "July",
        "August",
        "September",
        "October",
        "November",
        "December",
    ]
    .into_iter()
    .find(|m| m.starts_with(*month))
    .ok_or_else(bad)?;
    let day = day.trim_start_matches('0');
    let (hour, minutes) = clock.split_once(':').ok_or_else(bad)?;
    let hour = hour.parse::<u8>().map_err(|_| bad())?;
    let period = if hour < 12 { "AM" } else { "PM" };
    Ok(format!(
        "{month} {day}, {year} at {}:{minutes} {period} {zone}",
        (hour + 11) % 12 + 1
    ))
}
