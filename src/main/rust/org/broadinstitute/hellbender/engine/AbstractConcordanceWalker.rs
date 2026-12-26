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
