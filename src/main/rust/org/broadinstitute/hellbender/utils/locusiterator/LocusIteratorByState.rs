//! Shared, streaming iterator state for the existing local and Spark walkers.
#![allow(non_snake_case)]
use super::{LocusWalkerContext, PileupElement, ReadDetails};
use crate::{
    failure::{Failure, HtsResult},
    interval_alignment_context_iterator_native::IntervalAlignmentContextIterator,
    queryname_sam::exception,
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{CigarOperator as Op, SAMFileHeader, SAMRecord};
use rupicard_jdk::java::util::hash_set::HashSet;
use std::{
    collections::{BTreeMap, HashMap},
    rc::Rc,
};

pub(crate) struct LocusIteratorByState<'a> {
    samples: HashMap<String, usize>,
    validateSamples: bool,
    readGroups: Option<HashMap<String, (usize, usize)>>,
    intervals: Option<HashMap<&'a str, Vec<(i32, i32)>>>,
    pending: [BTreeMap<i32, Vec<PileupElement>>; 2],
    recycled: Option<Vec<Vec<PileupElement>>>,
    reference: Option<ReferenceContext>,
    contig: String,
    previous: Option<(i32, i32)>,
    emptyLoci: Option<IntervalAlignmentContextIterator>,
    includeNs: bool,
    // An N can span megabases. Keep a single cursor per active skipped region.
    skips: BTreeMap<i32, Vec<(i32, PileupElement)>>,
    verbose: bool,
    checkMates: bool,
    activityReads: bool,
    downsampling: bool,
    maxLength: Option<i32>,
}

// Fields shared by every aligned position of a read. Keep the element
// constructor in the insertion loop so the result can go straight into
// the destination vector.
struct PileupSource<'r> {
    bases: &'r [u8],
    quals: &'r [u8],
    sample: usize,
    reverse: bool,
    mappingQuality: u8,
    fragmentLength: i32,
    details: Option<Rc<ReadDetails>>,
}

impl PileupSource<'_> {
    #[cold]
    fn bounds(index: i32, len: usize) -> Failure {
        Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {len}"
        ))
    }

    #[inline(always)]
    fn element(&self, offset: i32, pos: i32, locus: i32, deletion: bool) -> HtsResult<PileupElement> {
        let (i, base, quality) = if deletion {
            (offset - 1, b'D', 16)
        } else {
            let i = offset + (locus - pos);
            let base = *self.bases.get(i as usize).ok_or_else(|| Self::bounds(i, self.bases.len()))?;
            let quality = *self.quals.get(i as usize).ok_or_else(|| Self::bounds(i, self.quals.len()))?;
            (i, base, quality)
        };
        Ok(PileupElement {
            sample: self.sample,
            base,
            quality,
            deletion,
            reverse: self.reverse,
            mappingQuality: self.mappingQuality,
            offset: i,
            fragmentLength: self.fragmentLength,
            read: self.details.clone(),
        })
    }
}

impl<'a> LocusIteratorByState<'a> {
    pub(crate) fn new(
        header: &SAMFileHeader,
        intervals: Option<&'a [SimpleInterval]>,
        reference: Option<ReferenceContext>,
        verbose: bool,
        maxLength: Option<i32>,
    ) -> HtsResult<Self> {
        let mut sampleSet = HashSet::new();
        let unsupported = || Failure(69, "Unsupported JDK sample set".into());
        for rg in header.getReadGroups() {
            sampleSet
                .add(rg.getSample().unwrap_or("").to_owned())
                .map_err(|_| unsupported())?;
        }
        let samples = sampleSet
            .iter()
            .map_err(|_| unsupported())?
            .cloned()
            .enumerate()
            .map(|(i, s)| (s, i))
            .collect();
        let intervals = intervals.map(|regions| {
            let mut byContig = HashMap::<_, Vec<_>>::new();
            for r in regions {
                byContig
                    .entry(r.getContig())
                    .or_default()
                    .push((r.getStart(), r.getEnd()));
            }
            byContig
        });
        Ok(Self {
            samples,
            validateSamples: false,
            readGroups: None,
            intervals,
            reference,
            verbose,
            checkMates: false,
            activityReads: false,
            downsampling: false,
            maxLength,
            pending: Default::default(),
            recycled: None,
            contig: String::new(),
            previous: None,
            emptyLoci: None,
            includeNs: false,
            skips: BTreeMap::new(),
        })
    }

    pub(crate) fn enableActivityReads(&mut self) {
        self.activityReads = true;
    }

    pub(crate) fn setNeedsMateInformation(&mut self, enabled: bool) {
        self.checkMates = enabled;
    }

    pub(crate) fn enableReadGroups(&mut self, header: &SAMFileHeader) {
        self.readGroups = Some(header.getReadGroups().iter().enumerate().filter_map(|(i, rg)| {
            let sample = self.samples[rg.getSample().unwrap_or("")];
            Some((rg.getReadGroupId()?.to_owned(), (i, sample)))
        }).collect());
    }

    pub(crate) fn setEmitEmptyLoci(&mut self, iter: Option<IntervalAlignmentContextIterator>) {
        self.emptyLoci = iter;
    }

    pub(crate) fn setPileupCache(&mut self, enabled: bool) {
        self.recycled = enabled.then(Vec::new);
    }

    pub(crate) fn recyclePileup(&mut self, mut elements: Vec<PileupElement>) {
        if let Some(pool) = &mut self.recycled {
            if (1..=256).contains(&elements.capacity()) && pool.len() < 64 {
                elements.clear();
                pool.push(elements);
            }
        }
    }

    pub(crate) fn setIncludeNs(&mut self, enabled: bool) {
        self.includeNs = enabled;
    }

    fn separateSamples(&self) -> bool {
        self.activityReads && !self.includeNs && self.samples.len() == 2
    }

    // The JDK sample order is fixed at construction. Append reads in encounter
    // order within each sample and merge only loci present in both streams.
    fn takeBefore(&mut self, start: i64) -> Option<(i32, Vec<PileupElement>)> {
        let [first, second] = &mut self.pending;
        let a = first.first_key_value().map(|(&p, _)| p);
        let b = second.first_key_value().map(|(&p, _)| p);
        let pos = match (a, b) {
            (Some(x), Some(y)) => x.min(y),
            (Some(x), None) | (None, Some(x)) => x,
            (None, None) => return None,
        };
        if i64::from(pos) >= start {
            return None;
        }
        if a != Some(pos) {
            return second.pop_first();
        }
        let (_, mut rows) = first.pop_first()?;
        if b == Some(pos) {
            let (_, mut tail) = second.pop_first()?;
            rows.append(&mut tail);
            self.recyclePileup(tail);
        }
        Some((pos, rows))
    }

    fn flushBefore(
        &mut self,
        start: i64,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        while let Some((pos, mut elements)) = self.takeBefore(start) {
            if self.includeNs {
                if let Some(spans) = self.skips.remove(&pos) {
                    for (until, element) in spans {
                        if pos < until {
                            self.pending[0].entry(pos + 1).or_default();
                            self.skips.entry(pos + 1).or_default().push((until, element.clone()));
                        }
                        elements.push(element);
                    }
                }
            }
            if self.downsampling {
                elements.retain(|p| {
                    p.read
                        .as_ref()
                        .and_then(|r| r.lastIncluded.as_ref())
                        .is_none_or(|last| pos <= last.get())
                });
                if elements.is_empty() {
                    continue;
                }
            }
            if self.samples.len() > 1 && !self.separateSamples() {
                elements.sort_by_key(|p| p.sample);
            }
            if let Some(gaps) = &mut self.emptyLoci {
                gaps.advanceAlignmentContextToCurrentInterval(
                    Some((&self.contig, pos)), &mut self.reference, emit,
                )?;
            }
            let reference = self
                .reference
                .as_mut()
                .map(|r| r.getBase(&self.contig, pos))
                .transpose()?;
            emit(LocusWalkerContext {
                contig: &self.contig,
                start: pos,
                reference,
                referenceReader: self.reference.as_mut(),
                elements: Some(&mut elements),
            })?;
            self.recyclePileup(elements);
        }
        Ok(())
    }

    pub(crate) fn validateSampleMembership(&mut self) {
        self.validateSamples = true;
    }

    pub(crate) fn sampleCount(&self) -> usize {
        self.samples.len().max(1)
    }

    pub(crate) fn sampleIndex(&self, read: &SAMRecord) -> HtsResult<usize> {
        Ok(self.sampleInfo(read)?.1)
    }

    fn sampleInfo<'r>(&self, read: &'r SAMRecord) -> HtsResult<(Option<&'r str>, usize)> {
        // Check the first read that passed the filters, not the header
        // alone. An empty input can legitimately have no samples.
        if self.validateSamples && self.samples.is_empty() {
            return Err(exception("java.lang.IllegalArgumentException", "samples list must not be empty"));
        }
        if !self.validateSamples && self.samples.len() <= 1 {
            return Ok((None, 0));
        }
        let rg = read.getReadGroup().map_err(|e| Failure(3, e.to_string()))?;
        let name = rg.and_then(|rg| rg.getSample());
        let index = self.samples.get(name.unwrap_or("")).ok_or_else(|| {
            if self.validateSamples {
                exception("java.lang.IllegalStateException", format!(
                    "Offered read with sample name {} to SamplePartitioner but this sample wasn't provided as one of possible samples at construction",
                    name.unwrap_or("null")
                ))
            } else {
                Failure(3, "Missing sample in reads header".into())
            }
        })?;
        Ok((name, *index))
    }

    pub(crate) fn addRead(
        &mut self,
        read: &SAMRecord,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.addSampledRead(read, None, emit)
    }

    pub(crate) fn addSampledRead(
        &mut self,
        read: &SAMRecord,
        lastIncluded: Option<Rc<std::cell::Cell<i32>>>,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.downsampling = lastIncluded.is_some();
        if !mapped(read) {
            return Ok(());
        }
        let name = read.getReferenceName();
        let start = read.getAlignmentStart();
        let index = read
            .getReferenceIndex()
            .map_err(|e| Failure(3, e.to_string()))?;
        if self.previous.is_some_and(|last| last > (index, start)) {
            return Err(Failure(
                69,
                "PileupSpark requires coordinate-sorted input.".into(),
            ));
        }
        self.previous = Some((index, start));
        if let Some(limit) = self.maxLength {
            let end = read
                .getAlignmentEnd()
                .map_err(|e| Failure(3, e.to_string()))?;
            let length = end.wrapping_sub(start).wrapping_add(1);
            if length > limit {
                return Err(Failure(3,format!(
                    "org.broadinstitute.hellbender.exceptions.UserException: Max size of locatable exceeded. Max size is {limit}, but locatable size is {length}. Try increasing shard size and/or padding. Locatable: {} {name}:{start}-{end}",
                    read.getReadName().unwrap_or("null")
                )));
            }
        }
        if self.contig != name {
            self.flushBefore(i64::MAX, emit)?;
            self.contig = name.to_owned();
        } else {
            self.flushBefore(i64::from(start), emit)?;
        }
        let mut activity = None;
        let (group, sample) = if let Some(groups) = &self.readGroups {
            let rg = read.getReadGroup().map_err(|e| Failure(3, e.to_string()))?;
            match rg.and_then(|r| r.getReadGroupId()).and_then(|id| groups.get(id)) {
                Some(&(i, sample)) => (Some(i), sample),
                None => (None, self.sampleIndex(read)?),
            }
        } else {
            if self.activityReads {
                let (sample, index) = self.sampleInfo(read)?;
                activity = Some(Box::new(crate::locus_read_native::LocusRead::fromView(
                    read, sample.map(|s| std::borrow::Cow::Owned(s.to_owned())),
                )?));
                (None, index)
            } else {
                (None, self.sampleIndex(read)?)
            }
        };
        let bases = read
            .tryGetReadBases()
            .map_err(|e| Failure(3, e.to_string()))?
            .unwrap_or_default();
        let quals = read
            .tryGetBaseQualities()
            .map_err(|e| Failure(3, e.to_string()))?
            .unwrap_or_default();
        // FragmentCollection.create only considers a mapped mate whose
        // alignment starts before the current read ends.
        let canOverlapMate = self.checkMates
            && read.getFlags() & 0x9 == 1
            && read.getMateReferenceName() != "*"
            && read.getMateAlignmentStart() != 0
            && read.getMateAlignmentStart()
                <= read
                    .getAlignmentEnd()
                    .map_err(|e| Failure(3, e.to_string()))?;
        let retain = self.verbose || self.downsampling || self.readGroups.is_some();
        let retain = retain || activity.is_some();
        let details = retain.then(|| {
            Rc::new(ReadDetails {
                group,
                activity,
                start,
                canOverlapMate,
                lastIncluded,
                improperPair: read.getFlags() & 1 != 0 && read.getFlags() & 0x0a != 2,
                name: if self.verbose {
                    read.getReadName().unwrap_or("null").to_owned()
                } else {
                    String::new()
                },
                length: bases.len(),
                mappingQuality: read.getMappingQuality(),
            })
        });
        let reverse = read.getFlags() & 0x10 != 0;
        let boundary = getAdaptorBoundary(read)?;
        let source = PileupSource {
            bases: &bases,
            quals: &quals,
            sample,
            reverse,
            mappingQuality: read.getMappingQuality() as u8,
            fragmentLength: read.getInferredInsertSize(),
            details,
        };
        // The adapter test is inclusive on one side of the boundary.
        // Testing the boundary itself keeps ReadUtils' signed-length and
        // missing-boundary rules. A clipped read can have no positions.
        let (firstKept, lastKept) = if !isBaseInsideAdaptor(read, boundary, boundary) {
            (i32::MIN, i32::MAX)
        } else if reverse {
            boundary.checked_add(1).map_or((1, 0), |lo| (lo, i32::MAX))
        } else {
            boundary.checked_sub(1).map_or((1, 0), |hi| (i32::MIN, hi))
        };
        let full = [(1, i32::MAX)];
        let ranges = match &self.intervals {
            Some(byContig) => byContig.get(name).map(Vec::as_slice).unwrap_or_default(),
            None => &full[..],
        };
        let mut region = ranges.partition_point(|&(_, end)| end < start);
        let stream = if self.separateSamples() { sample } else { 0 };
        let pending = &mut self.pending[stream];
        let (mut pos, mut offset) = (start, 0i32);
        for element in read
            .getCigar()
            .map_err(|e| Failure(3, e.to_string()))?
            .getCigarElements()
        {
            let op = element.getOperator();
            let length = element.getLength();
            if op.consumesReferenceBases() {
                let last = pos.wrapping_add(length).wrapping_sub(1);
                if op != Op::N || self.includeNs {
                    // D consumes reference only and reports the previous
                    // read offset. I and S consume read bases only. H and
                    // P consume neither. N uses the previous read offset.
                    let deletion = op == Op::D;
                    while let Some(&(from, to)) = ranges.get(region) {
                        if from > last {
                            break;
                        }
                        if op == Op::N {
                            let mut lo = pos.max(from);
                            let mut hi = last.min(to);
                            if isBaseInsideAdaptor(read, boundary, lo) {
                                lo = boundary.saturating_add(1);
                            }
                            if isBaseInsideAdaptor(read, boundary, hi) {
                                hi = boundary.saturating_sub(1);
                            }
                            if lo <= hi {
                                let i = offset - 1;
                                if i < 0 {
                                    return Err(crate::queryname_sam::exception(
                                        "java.lang.IllegalArgumentException",
                                        "Cannot make a pileup element from an edge alignment state",
                                    ));
                                }
                                let quality = *quals.get(i as usize).ok_or("Missing base quality")?;
                                let base = *bases.get(i as usize).ok_or("Missing read base")?;
                                let element = PileupElement {
                                    sample, base, quality, reverse, deletion: false, offset: i,
                                    mappingQuality: read.getMappingQuality() as u8,
                                    fragmentLength: read.getInferredInsertSize(),
                                    read: source.details.clone(),
                                };
                                pending.entry(lo).or_default();
                                self.skips.entry(lo).or_default().push((hi, element));
                            }
                            if to > last {
                                break;
                            }
                            region += 1;
                            continue;
                        }
                        let mut loci = pos.max(from).max(firstKept)..=last.min(to).min(lastKept);
                        if self.recycled.is_some() && !loci.is_empty() {
                            // An aligned run usually overlaps a populated prefix.
                            // Seek once, stopping at the first gap. The sparse
                            // suffix uses ordinary lookups.
                            for (&locus, pileup) in pending.range_mut(loci.clone()) {
                                if *loci.start() != locus { break; }
                                loci.next();
                                pileup.push(source.element(offset, pos, locus, deletion)?);
                            }
                        }
                        for locus in loci {
                            let element = source.element(offset, pos, locus, deletion)?;
                            pending.entry(locus).or_insert_with(|| {
                                self.recycled.as_mut().and_then(Vec::pop).unwrap_or_default()
                            }).push(element);
                        }
                        if to > last {
                            break;
                        }
                        region += 1;
                    }
                }
                pos = last.wrapping_add(1);
            }
            if op.consumesReadBases() {
                offset = offset.wrapping_add(length);
            }
        }
        Ok(())
    }

    /// ReadStateManager.collectPendingReads sees an unmapped start as zero.
    /// Existing read states drain before readStartsAtCurrentPosition compares
    /// the null contig of the first unmapped read to itself.
    pub(crate) fn rejectUnmappedRead(
        &mut self, emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.flushBefore(i64::MAX, emit)?;
        Err(crate::queryname_sam::exception("java.lang.NullPointerException",
            r#"Cannot invoke "String.equals(Object)" because the return value of "org.broadinstitute.hellbender.utils.read.GATKRead.getContig()" is null"#))
    }

    pub(crate) fn finish(
        mut self,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.flushBefore(i64::MAX, emit)?;
        if let Some(gaps) = &mut self.emptyLoci {
            gaps.advanceAlignmentContextToCurrentInterval(None, &mut self.reference, emit)?;
        }
        if let Some(reference) = self.reference {
            reference.close()?;
        }
        Ok(())
    }
}
