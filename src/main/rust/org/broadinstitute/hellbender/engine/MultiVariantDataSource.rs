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
        util::{CloseableIterator, MergingIterator},
        SAMSequenceDictionary,
    },
    variant::{
        variantcontext::{VariantContext, VariantContextBuilder},
        vcf::{VCFFileReader, VCFHeader, VCFReader, VCFUtils},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{cell::Cell, collections::HashMap, io, iter::Peekable, rc::Rc};

// MergingIterator retains a copy of the previous ordering key. Leave the
// record itself with the consumer, including its deferred genotype decoder.
#[derive(Clone)]
struct Row {
    key: (i32, i32),
    driver: usize,
    value: Rc<Cell<Option<HtsResult<VariantContext>>>>,
}
struct Input<I: Iterator>(Option<Peekable<I>>);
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

pub(crate) fn traverseNamedVariants(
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
        inputs.push(Input(Some(Box::new(rows).peekable())));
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
                    return Err(user(format!("Input {raw} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile")));
                }
                additional.push(reader);
            }
        }
        let mut this = Self {
            names,
            additional,
            mergedHeader: None,
            dictionary: None,
        };
        if !this.additional.is_empty() {
            let mut headers = std::iter::once(base.getHeaderForVariants().clone())
                .chain(this.additional.iter().map(|r| r.getHeader().clone()))
                .collect::<Vec<_>>();
            for (i, h) in headers.iter_mut().enumerate() {
                if h.getSequenceDictionary().map_err(user)?.is_none() {
                    let p = HtsPath::new(&args.values("variant")[i]).map_err(user)?;
                    if let Some(d) =
                        crate::index_utils_native::createSequenceDictionaryFromFeatureIndex(
                            p.toPath().map_err(user)?,
                            p.getURIString(),
                        )?
                    {
                        h.setSequenceDictionary(&d).map_err(internal)?;
                    }
                }
            }
            if crossValidation && !enabled(args, "disable-sequence-dictionary-validation", false) {
                this.validateAllSequenceDictionaries(&headers)?;
            }
            let (header, dict) = Self::mergedHeader(&this.names, &mut headers)?;
            base.installMergedDictionary(dict.clone());
            this.dictionary = Some(dict);
            this.mergedHeader = Some(header);
        }
        Ok(this)
    }

    pub(crate) fn getHeader<'a>(&'a self, base: &'a VariantWalkerBase) -> &'a VCFHeader {
        self.mergedHeader
            .as_ref()
            .unwrap_or_else(|| base.getHeaderForVariants())
    }
    fn validateAllSequenceDictionaries(&self, headers: &[VCFHeader]) -> HtsResult<()> {
        let mut contigs = HashMap::new();
        for (i, header) in headers.iter().enumerate() {
            if let Some(dict) = header.getSequenceDictionary().map_err(user)? {
                Self::getDataSourceDictionaryAndValidate(
                    i, &dict, &self.names, headers, &mut contigs, false,
                )?;
            }
        }
        Ok(())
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
        paths: &[HtsPath],
        indexed: &[bool],
        validate: bool,
        mut collect: impl FnMut(&SAMSequenceDictionary) -> HtsResult<()>,
    ) -> HtsResult<Option<SAMSequenceDictionary>> {
        let mut contigs = HashMap::<String, (usize, i32, Option<String>)>::new();
        for i in 0..headers.len() {
            let embedded = headers[i].getSequenceDictionary().map_err(user)?;
            let missing = embedded.as_ref().is_none_or(|d| d.isEmpty());
            let dictionary = crate::feature_data_source_native::variant_track::dictionaryForVariants(
                embedded, indexed[i].then_some(&paths[i]),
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
                Self::getDataSourceDictionaryAndValidate(i, &dict, names, headers, &mut contigs, true)?;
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
        listContigs: bool,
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
                if !listContigs {
                    return Err(user(format!(
                        "Incompatible sequence dictionaries for {} and {}: {why}",
                        names[i], names[*j]
                    )));
                }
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
        let Some(dict) = self.dictionary.as_ref() else {
            return base.traverse(|v| apply(v, &self.names[0]));
        };
        let ranges = base.getIntervals().to_vec();
        for i in 0..ranges.len().max(1) {
            let previous = i.checked_sub(1).and_then(|p| ranges.get(p));
            let mut inputs = Vec::with_capacity(self.names.len());
            for (driver, r) in std::iter::once(base.drivingReader())
                .chain(self.additional.iter_mut().map(|reader| reader as &mut dyn VCFReader))
                .enumerate()
            {
                let cursor = match ranges.get(i) {
                    Some(interval) => {
                        r.query(interval.getContig(), interval.getStart(), interval.getEnd())
                    }
                    None => r.iterator(),
                }
                .map_err(user)?;
                let rows=cursor.filter_map(move|piece|{
                    let mut result=piece.map_err(user);
                    let mut key=(-1,0);
                    if let Ok(vc)=&result{
                        if previous.is_some_and(|p|p.getContig()==vc.getContig()&&p.getStart()<=vc.getEnd()&&p.getEnd()>=vc.getStart()){return None;}
                        key=(dict.getSequenceIndex(vc.getContig()),vc.getStart());
                        if key.0<0{
                            result=Err(exception("java.lang.NullPointerException","Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null"));
                        }
                    }
                    Some(Row{key,driver,value:Rc::new(Cell::new(Some(result)))})
                });
                inputs.push(Input(Some(rows.peekable())));
            }
            let mut merged = MergingIterator::withComparatorName(
                |a: &Row, b: &Row| a.key.cmp(&b.key) as i32,
                inputs,
                "htsjdk.variant.variantcontext.VariantContextComparator",
            )
            .map_err(internal)?;
            for item in merged.by_ref() {
                let row = item.map_err(|e| exception(e.className(), e))?;
                let v = row
                    .value
                    .take()
                    .ok_or_else(|| Failure(3, "Unexpected duplicate merge entry".into()))??;
                apply(v, &self.names[row.driver])?;
            }
            merged.close();
        }
        Ok(())
    }
    pub(crate) fn close(mut self) -> HtsResult<()> {
        for reader in &mut self.additional {
            reader.close().map_err(user)?;
        }
        Ok(())
    }
}

// Source order alone does not break ties. A Java PriorityQueue retains its
// heap between consecutive starts, so changing a prior start can change the
// first observed alternate allele at a later locus.
type Records<'a> = Box<dyn Iterator<Item = io::Result<VariantContext>> + 'a>;
type Record = (usize, Rc<io::Result<VariantContext>>);
struct Source<'a>(std::iter::Peekable<Records<'a>>, usize);
impl Iterator for Source<'_> {
    type Item = Record;
    fn next(&mut self) -> Option<Record> {
        self.0.next().map(|record| (self.1, Rc::new(record)))
    }
}
impl CloseableIterator for Source<'_> {
    fn hasNext(&mut self) -> bool {
        self.0.peek().is_some()
    }
    fn close(&mut self) {
        self.0 = (Box::new(std::iter::empty()) as Records<'_>).peekable();
    }
}

pub(crate) fn getMergedIteratorFromDataSources(
    readers: &mut [VCFFileReader],
    dictionary: &SAMSequenceDictionary,
    intervals: Option<&[SimpleInterval]>,
    startsOnly: bool,
    apply: impl FnMut(&mut Vec<VariantContext>) -> HtsResult<()>,
) -> HtsResult<()> {
    getMergedIteratorWithSource(
        readers,
        dictionary,
        intervals,
        startsOnly,
        |_, vc| vc,
        apply,
    )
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
    mut apply: impl FnMut(&mut Vec<T>, &[usize], Option<(usize, &VariantContext)>) -> HtsResult<()>,
) -> HtsResult<()> {
    let mut sources = Vec::with_capacity(readers.len());
    for (source, reader) in readers.iter_mut().enumerate() {
        let records: Records<'_> = match intervals {
            None => reader.iterator().map_err(user)?,
            Some([range]) => reader
                .query(range.getContig(), range.getStart(), range.getEnd())
                .map_err(user)?,
            Some(ranges) => Box::new(crate::feature_interval_iterator_native::queryVariants(
                reader, ranges,
            )),
        };
        sources.push(Source(records.peekable(), source));
    }
    let key = |vc: &VariantContext| (dictionary.getSequenceIndex(vc.getContig()), vc.getStart());
    let compare = |a: &Record, b: &Record| match (a.1.as_ref(), b.1.as_ref()) {
        (Ok(x), Ok(y)) => key(x).cmp(&key(y)) as i32,
        _ => 0,
    };
    let merged = MergingIterator::withComparatorName(
        compare,
        sources,
        "htsjdk.variant.variantcontext.VariantContextComparator",
    )
    .map_err(user)?;
    let mut group = Vec::<Record>::new();
    let mut previous: Option<(i32, i32)> = None;
    let mut first = 0;
    let mut records = Vec::new();
    let mut drivers = Vec::new();
    // MergingIterator only retains the most recently returned record.
    // At each new position the preceding group is uniquely owned.
    let mut emit = |group: &mut Vec<Record>, next: Option<(usize, &VariantContext)>| -> HtsResult<()> {
        for (index, value) in group.drain(..) {
            if KEEP_SOURCES { drivers.push(index); }
            records.push(project(
                index,
                match Rc::try_unwrap(value) {
                    Ok(result) => result.map_err(user)?,
                    Err(value) => value.as_ref().as_ref().map_err(user)?.clone(),
                },
            ));
        }
        apply(&mut records, &drivers, next)?;
        records.clear();
        drivers.clear();
        Ok(())
    };
    for record in merged {
        let record = record.map_err(user)?;
        let vc = record.1.as_ref().as_ref().map_err(user)?;
        let at = key(vc);
        if at.0 < 0 {
            return Err(user(format!(
                "Contig {} is not present in the reference dictionary",
                vc.getContig()
            )));
        }
        if startsOnly
            && intervals.is_some_and(|r| {
                !r.iter().any(|i| {
                    i.getContig() == vc.getContig()
                        && i.getStart() <= vc.getStart()
                        && i.getEnd() >= vc.getStart()
                })
            })
        {
            continue;
        }
        if previous.is_some_and(|p| p.0 != at.0 || startsNewGroup(first, p.1, at.1)) {
            emit(&mut group, Some((record.0, vc)))?;
        }
        if group.is_empty() { first = at.1; }
        previous = Some(at);
        group.push(record);
    }
    if !group.is_empty() {
        emit(&mut group, None)?;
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
