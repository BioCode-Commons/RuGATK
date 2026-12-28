//! Local VCF inputs for record-wise and grouped multi-variant traversal.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
    required_interval_argument_collection::checkIndex,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
    variant_walker_base_native::{enabled, featureTagName, internal, VariantWalkerBase},
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        util::{CloseableIterator, Locatable, MergingIterator, OverlapDetector},
        SAMSequenceDictionary,
    },
    variant::{
        variantcontext::{VariantContext, VariantContextBuilder},
        vcf::{VCFFileReader, VCFHeader, VCFReader, VCFUtils},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{cell::Cell, collections::HashMap, io, iter::Peekable};

// The full-file cursor already implements Tribble's lookahead. An interval
// query adds one more level to match FeatureIntervalIterator.next().
enum DrivingCursor<'r, I> {
    Whole(Box<dyn ruhtsjdk::htsjdk::tribble::CloseableTribbleIterator<VariantContext> + 'r>),
    Bounded { stream: I, pending: Option<VariantContext> },
}

impl<I: Iterator<Item = io::Result<VariantContext>>> DrivingCursor<'_, I> {
    fn loadNextRecord(&mut self) -> HtsResult<Option<VariantContext>> {
        use crate::feature_interval_iterator_native::queryFailure;
        match self {
            Self::Whole(cursor) => cursor.next().transpose().map_err(queryFailure),
            Self::Bounded { stream, pending } => {
                let Some(current) = pending.take() else { return Ok(None) };
                *pending = stream.next().transpose().map_err(queryFailure)?;
                Ok(Some(current))
            }
        }
    }
}

impl<I> Drop for DrivingCursor<'_, I> {
    fn drop(&mut self) {
        if let Self::Whole(cursor) = self {
            cursor.close();
        }
    }
}

// Queue operations move this handle. Keep the cursor and its pending
// VariantContext at a stable address for the lifetime of the source.
struct Input<I: Iterator>(Option<Box<Peekable<I>>>);
impl<I: Iterator> Iterator for Input<I> {
    type Item = I::Item;
    fn next(&mut self) -> Option<Self::Item> {
        self.0.as_mut()?.next()
    }
}
impl<I: Iterator> CloseableIterator for Input<I> {
    fn hasNext(&mut self) -> bool {
        self.0.as_mut().is_some_and(|i| i.peek().is_some())
    }
    fn close(&mut self) {
        self.0 = None;
    }
}

// The merged queue keeps the previous sort key and prefetches the next
// record from the same input before yielding its current one. Two slots per
// file suffice to transfer both records without cloning genotype data.
#[derive(Clone, Copy)]
struct MergeRow {
    driver: usize,
    slot: usize,
    contig: i32,
    start: i32,
}

fn missingContig() -> Failure {
    exception(
        "java.lang.NullPointerException",
        "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null",
    )
}

pub(crate) fn getMergedIteratorFromDataSources(
    first: &mut VCFFileReader,
    additional: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: &[SimpleInterval],
    mut apply: impl FnMut(usize, VariantContext) -> HtsResult<()>,
) -> HtsResult<()> {
    use crate::feature_interval_iterator_native::{queryFailure, queryVariants};
    use std::cell::OnceCell;

    if additional.is_empty() {
        return crate::feature_interval_iterator_native::traverseVariants(
            first, intervals, |vc| apply(0, vc),
        );
    }
    let count = 1 + additional.len();
    let records: Vec<_> = (0..count)
        .map(|_| [Cell::new(None), Cell::new(None)])
        .collect();
    let failure = OnceCell::<Failure>::new();
    let mut inputs = Vec::with_capacity(count);
    for (driver, reader) in std::iter::once(first).chain(additional.iter_mut()).enumerate() {
        // FeatureDataSource.iterator() primes all source iterators in order
        // before the merging iterator constructs its priority queue.
        let mut cursor = if intervals.is_empty() {
            DrivingCursor::Whole(reader.iterator().map_err(queryFailure)?)
        } else {
            let mut stream = queryVariants(reader, intervals);
            let pending = stream.next().transpose().map_err(queryFailure)?;
            DrivingCursor::Bounded { stream, pending }
        };
        let slots = &records[driver];
        let error = &failure;
        let mut slot = 0;
        let rows = std::iter::from_fn(move || {
            if error.get().is_some() {
                return None;
            }
            let current = match cursor.loadNextRecord() {
                Ok(record) => record?,
                Err(cause) => {
                    let _ = error.set(cause);
                    return None;
                }
            };
            // VariantContextComparator indexes canonical names only.
            // Cache the dictionary index in the row's ordering key.
            let contig = dictionary.getSequence(current.getContig())
                .filter(|sequence| sequence.getSequenceName() == Some(current.getContig()))
                .map_or(-1, |sequence| sequence.getSequenceIndex());
            let row = MergeRow { driver, slot, contig, start: current.getStart() };
            slots[slot].set(Some(current));
            slot ^= 1;
            Some(row)
        });
        inputs.push(Input(Some(Box::new(rows.peekable()))));
    }
    if dictionary.isEmpty() {
        ruhtsjdk::htsjdk::variant::variantcontext::VariantContextComparator::fromDictionary(dictionary)
            .map_err(|e| exception(e.className(), e))?;
    }
    let compare = |a: &MergeRow, b: &MergeRow| {
        if failure.get().is_some() {
            return 0;
        }
        if a.contig < 0 || b.contig < 0 {
            let _ = failure.set(missingContig());
            return 0;
        }
        let diff = a.contig.wrapping_sub(b.contig);
        if diff == 0 { a.start.wrapping_sub(b.start) } else { diff }
    };
    // One Java priority queue spans the entire traversal. Resetting it
    // between regions would reorder ties at the first site of a new region.
    let mut merged = MergingIterator::withComparatorName(
        compare, inputs, "htsjdk.variant.variantcontext.VariantContextComparator",
    ).map_err(internal)?;
    let result = (|| -> HtsResult<()> {
        while failure.get().is_none() {
            let Some(item) = merged.next() else { break };
            // hasNext/next can advance the source before delivery. Such
            // failures take precedence over both ordering and apply().
            if failure.get().is_some() {
                break;
            }
            let row = item.map_err(|e| exception(e.className(), e))?;
            let vc = records[row.driver][row.slot].take()
                .ok_or_else(|| Failure(3, "Unexpected duplicate merge entry".into()))?;
            apply(row.driver, vc)?;
        }
        Ok(())
    })();
    merged.close();
    drop(merged);
    result?;
    failure.into_inner().map_or(Ok(()), Err)
}

pub(crate) struct MultiVariantDataSource {
    names: Vec<String>,
    additional: Vec<VCFFileReader>,
    mergedHeader: Option<VCFHeader>,
    dictionary: Option<SAMSequenceDictionary>,
}

impl MultiVariantDataSource {
    pub(crate) fn new(args: &ParsedArguments<'_>, base: &mut VariantWalkerBase) -> HtsResult<Self> {
        Self::newWithCrossValidation(args, base, true)
    }

    pub(crate) fn newWithCrossValidation(
        args: &ParsedArguments<'_>,
        base: &mut VariantWalkerBase,
        crossValidation: bool,
    ) -> HtsResult<Self> {
        let mut names = Vec::new();
        let mut additional = Vec::new();
        let mut queryable = vec![false];
        let mut unindexed = None;
        let mut seen = std::collections::HashSet::new();
        for (i, (raw, tag)) in args
            .values("variant")
            .iter()
            .zip(args.tags("variant"))
            .enumerate()
        {
            let input = HtsPath::new(raw).map_err(user)?;
            let path = input.toPath().map_err(user)?;
            let logicalName = tag.as_deref().map(featureTagName);
            names.push(Self::featureName(raw, tag.as_deref(), &input, &mut seen)?);
            if i > 0 {
                if !path.try_exists().map_err(user)? {
                    return Err(user(format!(
                        "Couldn't read file {}. Error was: It doesn't exist.",
                        input.getURI()
                    )));
                }
                let mut reader = VCFFileReader::withRequirement(path, false).map_err(user)?;
                let indexed = reader.isQueryable().map_err(user)?;
                checkIndex(raw, logicalName, indexed)?;
                if !base.getIntervals().is_empty() && !indexed {
                    unindexed.get_or_insert(raw);
                }
                queryable.push(indexed);
                additional.push(reader);
            }
        }
        let mut this = Self {
            names,
            additional,
            mergedHeader: None,
            dictionary: None,
        };
        // The first reader belongs to VariantWalkerBase. A single embedded
        // header is already complete and does not require a copy or merge.
        let missing = base.getHeaderForVariants().getContigLines().is_empty();
        if !this.additional.is_empty() || missing {
            if missing {
                queryable[0] = base.drivingReader().isQueryable().map_err(user)?;
            }
            let mut headers = std::iter::once(base.getHeaderForVariants().clone())
                .chain(this.additional.iter().map(|r| r.getHeader().clone()))
                .collect::<Vec<_>>();
            let validate = crossValidation
                && !enabled(args, "disable-sequence-dictionary-validation", false);
            let _ = Self::prepareHeaders(
                &this.names, &mut headers, args.values("variant"), &queryable, validate, |_| Ok(()),
            )?;
            if this.additional.is_empty() {
                this.mergedHeader = headers.pop();
            } else {
                let (header, dict) = Self::mergedHeader(&this.names, &mut headers)?;
                if !Self::isIndexDictionary(&dict)
                    || base.getBestAvailableSequenceDictionary().is_none_or(Self::isIndexDictionary)
                {
                    base.installMergedDictionary(dict.clone());
                }
                this.dictionary = Some(dict);
                this.mergedHeader = Some(header);
            }
        }
        // MultiVariantWalker.onStartup applies the bounds only after all
        // input headers have been checked and the merge order established.
        if let Some(raw) = unindexed {
            return Err(user(format!("Input {raw} must support random access to enable traversal by intervals. If it's a file, please index it using the bundled tool IndexFeatureFile")));
        }
        Ok(this)
    }

    pub(crate) fn drivingNames(&self) -> &[String] {
        &self.names
    }

    /// Test the union of sample names, including the case where the same
    /// sample is present in more than one input VCF.
    pub(crate) fn isSingleSample(&self, base: &VariantWalkerBase) -> bool {
        let mut samples = std::iter::once(base.getHeaderForVariants())
            .chain(self.additional.iter().map(|r| r.getHeader()))
            .flat_map(|header| header.getGenotypeSamples());
        samples.next().is_some_and(|first| samples.all(|x| x == first))
    }

    pub(crate) fn getHeader<'a>(&'a self, base: &'a VariantWalkerBase) -> &'a VCFHeader {
        self.mergedHeader
            .as_ref()
            .unwrap_or_else(|| base.getHeaderForVariants())
    }
    pub(crate) fn featureName<'a>(
        raw: &'a str,
        tag: Option<&'a str>,
        input: &HtsPath,
        seen: &mut std::collections::HashSet<(&'a str, Option<&'a str>, Vec<&'a str>)>,
    ) -> HtsResult<String> {
        let absolute = input.getURIPath().unwrap_or(raw);
        let logicalName = tag.map(featureTagName);
        let name = logicalName.unwrap_or(absolute);
        // FeatureInput.equals also compares the raw argument, and
        // GATKPath compares the tag attributes as a map. Barclay has
        // validated distinct attribute keys, so order only this view.
        let mut attributes = tag.and_then(|t| t.split_once(','))
            .map(|(_, rest)| rest.split(',').collect::<Vec<_>>())
            .unwrap_or_default();
        attributes.sort_unstable();
        if !seen.insert((raw, logicalName, attributes)) {
            let repr = if tag.is_some() {
                format!("{name}:{absolute}")
            } else {
                absolute.to_owned()
            };
            return Err(user(format!(
                "Bad input: Feature inputs must be unique: {repr}"
            )));
        }
        Ok(name.to_owned())
    }

    pub(crate) fn mergedHeader(
        names: &[String],
        headers: &mut Vec<VCFHeader>,
    ) -> HtsResult<(VCFHeader, SAMSequenceDictionary)> {
        // The merged data source tracks the union of samples separately.
        // Its merged VCFHeader contains metadata only, as in GATK.
        let header = VCFHeader::fromMetaData(
            VCFUtils::smartMergeHeaders(headers, true).map_err(internal)?,
        );
        Self::validateUniqueNames(names, headers)?;
        let dict = header.getSequenceDictionary().map_err(user)?.ok_or_else(|| user(
            "No sequence dictionary was found for any input. When using multiple inputs, at least one input must have a sequence dictionary, or an index from which a sequence dictionary can be derived.",
        ))?;
        Ok((header, dict))
    }

    pub(crate) fn validateUniqueNames(names: &[String], headers: &[VCFHeader]) -> HtsResult<()> {
        // getSortedSamples first builds a name-to-header map with
        // Collectors.toMap. Distinct paths with the same tag are an
        // error even when their sample names are disjoint.
        let mut by_name = HashMap::new();
        for (name, h) in names.iter().zip(headers.iter()) {
            if let Some(first) = by_name.insert(name, h) {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    format!("Duplicate key {name} (attempted merging values {first} and {h})"),
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn isIndexDictionary(dict: &SAMSequenceDictionary) -> bool {
        dict.getSequences().iter().all(|seq| {
            seq.getSequenceLength() == ruhtsjdk::htsjdk::samtools::SAMSequenceRecord::UNKNOWN_SEQUENCE_LENGTH
        })
    }

    // GATK validates the dictionary returned by each FeatureDataSource,
    // which can be recovered from an index, then merges the updated headers.
    // Parse each source once, retaining the actual dictionary for a singleton.
    pub(crate) fn prepareHeaders(
        names: &[String],
        headers: &mut [VCFHeader],
        paths: &[String],
        indexed: &[bool],
        validate: bool,
        mut collect: impl FnMut(&SAMSequenceDictionary) -> HtsResult<()>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        let mut contigs = HashMap::<String, (usize, i32, Option<String>)>::new();
        for i in 0..headers.len() {
            let embedded = headers[i].getSequenceDictionary().map_err(user)?;
            let missing = embedded.is_none();
            let input = (missing && indexed[i])
                .then(|| HtsPath::new(&paths[i]))
                .transpose()
                .map_err(user)?;
            let dictionary = crate::feature_data_source_native::variant_track::dictionaryForVariants(
                embedded, input.as_ref(),
            )?;
            let Some(dict) = dictionary else {
                if validate && crate::command_line_program_native::warnEnabled() {
                    eprintln!("WARN  MultiVariantDataSource - A sequence dictionary is required for each input when using multiple inputs, and one could not be obtained for feature input: {}. The input may not exist or may not have a valid header", names[i]);
                }
                continue;
            };
            // Replacing an embedded contig line would discard attributes that
            // are not round-tripped by VCFContigHeaderLine.fromSequenceRecord.
            if missing {
                headers[i].setSequenceDictionary(&dict).map_err(internal)?;
            }
            if validate && headers.len() > 1 {
                Self::getDataSourceDictionaryAndValidate(i, &dict, names, headers, &mut contigs)?;
            }
            collect(&dict)?;
            if headers.len() == 1 {
                return Ok(Some(dict));
            }
        }
        Ok(None)
    }

    fn getDataSourceDictionaryAndValidate(
        i: usize,
        dict: &SAMSequenceDictionary,
        names: &[String],
        headers: &[VCFHeader],
        contigs: &mut HashMap<String, (usize, i32, Option<String>)>,
    ) -> HtsResult<()> {
        for r in dict.getSequences() {
            let Some(name) = r.getSequenceName() else { continue };
            let length = r.getSequenceLength();
            let Some((j, previous, md5)) = contigs.get(name) else {
                // Check every later source against the first, not the most
                // recent one. An unknown length in that first source matters.
                contigs.insert(name.to_owned(), (i, length, r.getMd5().map(str::to_owned)));
                continue;
            };
            let reason = if length != 0 && *previous != 0 && *previous != length {
                Some(format!(
                    "Incompatible sequences found ({name}: {length}) and ({name}: {previous})"
                ))
            } else {
                match (md5.as_deref(), r.getMd5()) {
                    (Some(a), Some(b)) if a != b => Some(format!(
                        "Incompatible sequence MD5 values found ({name}: {b}) and ({name}: {a})"
                    )),
                    (Some(hash), None) | (None, Some(hash)) => {
                        if crate::command_line_program_native::warnEnabled() {
                            eprintln!("WARN  MultiVariantDataSource - The MD5 value ({hash}) for sequence ({name}) is present in at least one input sequence dictionary but missing in at least one other input sequence dictionary. In the case where an input VCF contains no embedded sequence dictionary, one may have been derived from the accompanying index; such derived dictionaries do not contain MD5 values and can result in this warning message.");
                        }
                        None
                    }
                    _ => None,
                }
            };
            if let Some(why) = reason {
                // ReadUtils.prettyPrintSequenceRecords lists contigs in input
                // order. Only allocate the diagnostic strings after a mismatch.
                let pretty = |n: usize| {
                    headers[n].getContigLines().into_iter().map(|line| line.getID())
                        .collect::<Vec<_>>().join(", ")
                };
                let source = &names[i];
                let target = &names[*j];
                return Err(user(format!(
                    "Input files {source} and {target} have incompatible contigs: {why}.\n  {source} contigs = [{}]\n  {target} contigs = [{}]",
                    pretty(i), pretty(*j),
                )));
            }
        }
        Ok(())
    }

    pub(crate) fn traverse(
        &mut self,
        base: &mut VariantWalkerBase,
        mut apply: impl FnMut(VariantContext, &str) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverseWithSource(base, |vc, _, name| apply(vc, name))
    }

    pub(crate) fn traverseWithSource(
        &mut self,
        base: &mut VariantWalkerBase,
        mut apply: impl FnMut(VariantContext, usize, &str) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let Some(dict) = self.dictionary.as_ref() else {
            if !base.getIntervals().is_empty() {
                return base.traverseWithReadAhead(|v| apply(v, 0, &self.names[0]));
            }
            return base.traverse(|v| apply(v, 0, &self.names[0]));
        };
        let (first, intervals) = base.drivingReaderWithIntervals();
        let names = &self.names;
        getMergedIteratorFromDataSources(first, &mut self.additional, dict, intervals, |driver, vc| {
            apply(vc, driver, &names[driver])
        })
    }
    pub(crate) fn close(mut self) -> HtsResult<()> {
        for reader in &mut self.additional {
            reader.close().map_err(user)?;
        }
        Ok(())
    }
}

// Borrow contig names for the detector's input and one-base lookups.
// The detector owns its index and retains only integer identifiers.
struct Span<'a> {
    contig: &'a str,
    start: i32,
    end: i32,
}

impl Locatable for Span<'_> {
    fn getContig(&self) -> Option<&str> { Some(self.contig) }
    fn getStart(&self) -> i32 { self.start }
    fn getEnd(&self) -> i32 { self.end }
}

/// Shared by MultiVariantWalkerGroupedByOverlap and GroupedOnStart.
pub(crate) struct StartIntervals(Option<OverlapDetector<usize>>);

impl StartIntervals {
    pub(crate) fn new(intervals: Option<&[SimpleInterval]>) -> HtsResult<Self> {
        let Some(intervals) = intervals else { return Ok(Self(None)) };
        let mut detector = OverlapDetector::new(0, 0);
        for (id, interval) in intervals.iter().enumerate() {
            let span = Span {
                contig: interval.getContig(),
                start: interval.getStart(),
                end: interval.getEnd(),
            };
            detector.addLhs(id, &span).map_err(internal)?;
        }
        Ok(Self(Some(detector)))
    }

    pub(crate) fn contains(&self, contig: &str, start: i32) -> bool {
        self.0.as_ref().is_none_or(|detector| {
            detector.overlapsAny(&Span { contig, start, end: start })
        })
    }

    pub(crate) fn isWithinInterval(&self, vc: &VariantContext) -> bool {
        self.contains(vc.getContig(), vc.getStart())
    }
}

// Keep the source index alongside the record while merging. It does not
// participate in the ordering or require rebuilding the VariantContext.
pub(crate) fn getMergedIteratorWithSource<T>(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    project: impl Fn(usize, VariantContext) -> T,
    mut apply: impl FnMut(&mut Vec<T>) -> HtsResult<()>,
) -> HtsResult<()> {
    getMergedIteratorWithNext::<T, false>(readers, dictionary, intervals, startsOnly,
        |_, last, current| last != current, project, |records, _, _| apply(records))
}

// MultiVariantWalkerGroupedOnStart dispatches a group when it sees the
// first record at the next start. The outer walker reports that record on
// failure. The final group is dispatched outside the traversal catch block.
pub(crate) fn getMergedIteratorWithNext<T, const KEEP_SOURCES: bool>(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    startsNewGroup: impl Fn(i32, i32, i32) -> bool,
    project: impl Fn(usize, VariantContext) -> T,
    apply: impl FnMut(&mut Vec<T>, &[usize], Option<(usize, &VariantContext)>) -> HtsResult<()>,
) -> HtsResult<()> {
    let starts = StartIntervals::new(intervals.filter(|_| startsOnly))?;
    getMergedIteratorWithStartIntervals::<T, KEEP_SOURCES>(
        readers, dictionary, intervals, startsOnly.then_some(&starts), startsNewGroup, project, apply,
    )
}

// CombineGVCFs also queries the same intervals while closing reference
// blocks. Accept its already constructed detector so only one index is built.
pub(crate) fn getMergedIteratorWithStartIntervals<T, const KEEP_SOURCES: bool>(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    starts: Option<&StartIntervals>,
    startsNewGroup: impl Fn(i32, i32, i32) -> bool,
    project: impl Fn(usize, VariantContext) -> T,
    mut apply: impl FnMut(&mut Vec<T>, &[usize], Option<(usize, &VariantContext)>) -> HtsResult<()>,
) -> HtsResult<()> {
    let (firstReader, additional) = readers.split_first_mut()
        .ok_or_else(|| user("One or more CloseableIterators must be provided."))?;
    let mut contig = String::new();
    let mut first = 0;
    let mut last = 0;
    let mut records = Vec::new();
    let mut drivers = Vec::new();
    // One priority queue for all ranges keeps the same tie order as
    // MultiVariantDataSource. The input record has already left the merge
    // queue, so the group can own it without reference counting or cloning.
    getMergedIteratorFromDataSources(
        firstReader, additional, dictionary, intervals.unwrap_or_default(),
        |index, vc| {
            if starts.is_some_and(|bounds| !bounds.isWithinInterval(&vc)) {
                return Ok(());
            }
            let start = vc.getStart();
            let changed = contig != vc.getContig();
            if !records.is_empty() && (changed || startsNewGroup(first, last, start)) {
                apply(&mut records, &drivers, Some((index, &vc)))?;
                records.clear();
                drivers.clear();
            }
            if changed {
                contig.clear();
                contig.push_str(vc.getContig());
            }
            if records.is_empty() {
                first = start;
            }
            last = start;
            if KEEP_SOURCES {
                drivers.push(index);
            }
            records.push(project(index, vc));
            Ok(())
        },
    )?;
    if !records.is_empty() {
        apply(&mut records, &drivers, None)?;
    }
    Ok(())
}

// MultiVariantDataSource associates each codec with its FeatureInput name.
// The name is observable on diagnostics. Materialize it only when needed.
pub(crate) fn describe(vc: &VariantContext, name: &str) -> String {
    let mut b = VariantContextBuilder::fromVariant(vc);
    b.source(name);
    b.makeOwned()
        .map(|v| v.to_string())
        .unwrap_or_else(|_| vc.to_string())
}
