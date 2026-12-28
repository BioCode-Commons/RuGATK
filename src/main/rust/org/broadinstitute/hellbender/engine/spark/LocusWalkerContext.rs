//! Streaming local LocusWalker and LocusWalkerSpark contexts. Preserve the input
//! order inside each sample and the JDK sample-set order at each locus.
#![allow(non_snake_case)]
use crate::interval_alignment_context_iterator_native::IntervalAlignmentContextIterator;
use crate::variant_walker::native::user;
use crate::{
    failure::{Failure, HtsResult},
    read_utils_native::{getAdaptorBoundary, isBaseInsideAdaptor},
    read_walker_native::mapped,
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{util::IOUtil, CigarOperator as Op, SAMFileHeader, SAMRecord};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::Locatable,
    tribble::{
        bed::{BEDCodec, FullBEDFeature},
        AbstractFeatureReader, FeatureReader,
    },
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_jdk::java::util::hash_set::HashSet;
use std::{
    collections::{BTreeMap, HashMap},
    rc::Rc,
};

pub(crate) struct ReadDetails {
    pub(crate) group: Option<usize>,
    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) activity: Option<Box<crate::locus_read_native::ActivityRead<'static>>>,
    pub(crate) name: String,
    pub(crate) start: i32,
    pub(crate) canOverlapMate: bool,
    pub(crate) improperPair: bool,
    lastIncluded: Option<Rc<std::cell::Cell<i32>>>,
    pub(crate) length: usize,
    pub(crate) mappingQuality: i32,
}

#[derive(Clone)]
pub(crate) struct PileupElement {
    pub(crate) mappingQuality: u8,
    pub(crate) sample: usize,
    pub(crate) base: u8,
    pub(crate) quality: u8,
    pub(crate) deletion: bool,
    pub(crate) reverse: bool,
    pub(crate) offset: i32,
    pub(crate) fragmentLength: i32,
    pub(crate) read: Option<Rc<ReadDetails>>,
}

pub(crate) struct LocusWalkerContext<'a> {
    pub(crate) contig: &'a str,
    pub(crate) start: i32,
    reference: Option<u8>,
    referenceReader: Option<&'a mut ReferenceContext>,
    elements: Option<&'a mut Vec<PileupElement>>,
}

impl LocusWalkerContext<'_> {
    pub(crate) fn empty(contig: &str, start: i32, reference: Option<u8>) -> LocusWalkerContext<'_> {
        LocusWalkerContext { contig, start, reference, referenceReader: None, elements: None }
    }
    pub(crate) fn getAlignmentContext(&self) -> &[PileupElement] {
        self.elements.as_deref().map(Vec::as_slice).unwrap_or_default()
    }
    /// ActivityProfileStateIterator retains the pileup across a lookahead.
    /// Other walkers only borrow it during their callback.
    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) fn takeAlignmentContext(self) -> Vec<PileupElement> {
        self.elements.map_or_else(Vec::new, std::mem::take)
    }
    pub(crate) fn getReferenceContext(&self) -> Option<u8> {
        self.reference
    }
    pub(crate) fn getReferenceBases(
        &mut self, leading: i32, trailing: i32,
    ) -> HtsResult<std::borrow::Cow<'_, [u8]>> {
        self.referenceReader.as_deref_mut().ok_or("Missing reference")?.getBases(
            self.contig, (self.start - leading).max(1), self.start.saturating_add(trailing),
        )
    }
    pub(crate) fn getFeatureContext(
        &self,
        inputs: &mut [FeatureInput],
        values: &mut String,
    ) -> HtsResult<()> {
        for input in inputs {
            input.getValues(self, values)?;
        }
        Ok(())
    }
}

enum Reader {
    Variants(VCFFileReader),
    Bed(Box<dyn FeatureReader<Record = FullBEDFeature, Header = ()>>),
}

enum Feature {
    Variant(VariantContext),
    Text(String),
}

struct Record {
    start: i32,
    end: i32,
    value: Feature,
}

impl Record {
    fn text(&mut self) -> HtsResult<&str> {
        // Avoid formatting long alleles or genotypes once per covered base.
        if let Feature::Variant(variant) = &self.value {
            self.value = Feature::Text(variant.toString().map_err(user)?);
        }
        match &self.value {
            Feature::Text(text) => Ok(text),
            _ => unreachable!(),
        }
    }

    fn bed(feature: FullBEDFeature) -> Self {
        // FullBEDFeature inherits Object.toString. The identity belongs to
        // the decoded object, not the genomic coordinates. Reuse its label
        // throughout one query cache and never expose memory addresses.
        use std::sync::atomic::{AtomicU32, Ordering};
        static NEXT: AtomicU32 = AtomicU32::new(1);
        let id = NEXT.fetch_add(1, Ordering::Relaxed) & 0x7fff_ffff;
        Self {
            start: feature.getStart(),
            end: feature.getEnd(),
            value: Feature::Text(format!("htsjdk.tribble.bed.FullBEDFeature@{id:x}")),
        }
    }
}

// FeatureDataSource queries 1,000 additional bases per cache miss.
pub(crate) struct FeatureInput {
    path: String,
    reader: Option<Reader>,
    contig: String,
    end: i32,
    records: std::collections::VecDeque<Record>,
}

impl FeatureInput {
    pub(crate) fn new(raw: &str) -> HtsResult<Self> {
        Self::open(raw, true)
    }

    pub(crate) fn local(raw: &str) -> HtsResult<Self> {
        Self::open(raw, false)
    }

    fn open(raw: &str, broadcast: bool) -> HtsResult<Self> {
        let spec = HtsPath::new(raw).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        if !broadcast && !path.exists() {
            return Err(user(format!("Couldn't read file {}. Error was: It doesn't exist.", spec.getURI())));
        }
        let compressed = IOUtil::hasBlockCompressedExtensionPath(path);
        let reader = if raw.ends_with(".vcf")
            || compressed
                && path.file_stem().is_some_and(|name| {
                    std::path::Path::new(name)
                        .extension()
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("vcf"))
                }) {
            let mut input = VCFFileReader::withRequirement(path, false).map_err(user)?;
            let hasIndex = input.isQueryable().map_err(user)?;
            if compressed && (!hasIndex || broadcast) {
                input.close().map_err(user)?;
                if !hasIndex {
                    return Err(user(format!("An index is required but was not found for file {raw}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.")));
                }
                // The upstream Tabix reader is serialized with a live
                // inflater. Do not report success where the original
                // local Spark job fails during feature broadcast.
                return Err(Failure(
                    3,
                    "com.esotericsoftware.kryo.KryoException: Unable to serialize the Tabix reader during feature broadcast".into(),
                ));
            }
            if hasIndex {
                Some(Reader::Variants(input))
            } else {
                input.close().map_err(user)?;
                None
            }
        } else if broadcast && raw.ends_with(".bed") && path.is_file() {
            let mut input =
                AbstractFeatureReader::getFeatureReaderWithRequirement(raw, BEDCodec::new(), false)
                    .map_err(user)?;
            if input.hasIndex().map_err(user)? {
                Some(Reader::Bed(input))
            } else {
                input.close().map_err(user)?;
                None
            }
        } else {
            return Err(Failure(
                69,
                if broadcast {
                    "PileupSpark metadata requires a local BED or VCF input."
                } else {
                    "Pileup metadata requires a local indexed VCF."
                }.into(),
            ));
        };
        Ok(Self {
            path: raw.to_owned(),
            reader,
            contig: String::new(),
            end: 0,
            records: Default::default(),
        })
    }

    fn getValues(&mut self, locus: &LocusWalkerContext, values: &mut String) -> HtsResult<()> {
        let Some(reader) = self.reader.as_mut() else {
            return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.UserException: Input {} must support random access to enable queries by interval. If it's a file, please index it using the bundled tool IndexFeatureFile",self.path)));
        };
        if locus.contig != self.contig || locus.start > self.end {
            self.contig = locus.contig.to_owned();
            self.end = locus.start.saturating_add(1000);
            self.records.clear();
            match reader {
                Reader::Variants(reader) => {
                    for row in reader
                        .query(locus.contig, locus.start, self.end)
                        .map_err(user)?
                    {
                        let row = row.map_err(user)?;
                        self.records.push_back(Record {
                            start: row.getStart(),
                            end: row.getEnd(),
                            value: Feature::Variant(row),
                        });
                    }
                }
                Reader::Bed(reader) => {
                    for row in reader
                        .query(locus.contig, locus.start, self.end)
                        .map_err(user)?
                    {
                        self.records.push_back(Record::bed(row.map_err(user)?));
                    }
                }
            }
        }
        while self
            .records
            .front()
            .is_some_and(|row| row.end < locus.start)
        {
            self.records.pop_front();
        }
        for row in &mut self.records {
            if row.start > locus.start {
                break;
            }
            if row.end >= locus.start {
                values.push_str(if values.is_empty() {
                    "[Feature(s): "
                } else {
                    ", "
                });
                values.push_str(row.text()?);
            }
        }
        Ok(())
    }

    pub(crate) fn close(mut self) -> HtsResult<()> {
        match &mut self.reader {
            Some(Reader::Variants(reader)) => reader.close().map_err(user),
            Some(Reader::Bed(reader)) => reader.close().map_err(user),
            None => Ok(()),
        }
    }
}

pub(crate) struct ContextIterator<'a> {
    samples: HashMap<String, usize>,
    readGroups: Option<HashMap<String, (usize, usize)>>,
    intervals: Option<HashMap<&'a str, Vec<(i32, i32)>>>,
    pending: BTreeMap<i32, Vec<PileupElement>>,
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
    #[cfg(not(feature = "htsjdk-jni"))]
    activityGroups: Option<HashMap<String, (usize, Option<String>)>>,
    downsampling: bool,
    maxLength: Option<i32>,
}

impl<'a> ContextIterator<'a> {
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
        Ok(Self::withSamples(samples, intervals, reference, verbose, maxLength))
    }

    fn withSamples(
        samples: HashMap<String, usize>,
        intervals: Option<&'a [SimpleInterval]>,
        reference: Option<ReferenceContext>,
        verbose: bool,
        maxLength: Option<i32>,
    ) -> Self {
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
        Self {
            samples,
            readGroups: None,
            intervals,
            reference,
            verbose,
            checkMates: false,
            #[cfg(not(feature = "htsjdk-jni"))]
            activityGroups: None,
            downsampling: false,
            maxLength,
            pending: BTreeMap::new(),
            recycled: None,
            contig: String::new(),
            previous: None,
            emptyLoci: None,
            includeNs: false,
            skips: BTreeMap::new(),
        }
    }

    /// AssemblyRegionIterator passes ReadUtils.getSamplesFromHeader to
    /// LIBS. Its TreeSet order becomes ReadStateManager's iteration order.
    #[cfg(not(feature = "htsjdk-jni"))]
    pub(crate) fn forActivity(header: &SAMFileHeader, intervals: &'a [SimpleInterval]) -> Self {
        let mut names: Vec<_> = header.getReadGroups().iter().filter_map(|g| g.getSample()).collect();
        names.sort_unstable_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
        names.dedup();
        let multiple = names.len() > 1;
        let samples: HashMap<String, usize> = names.into_iter().enumerate()
            .map(|(i, s)| (s.to_owned(), i)).collect();
        let groups = header.getReadGroups().iter().filter_map(|group| {
            let id = group.getReadGroupId()?;
            let name = header.getReadGroup(id)?.getSample()?;
            Some((id.to_owned(), (samples[name], multiple.then(|| name.to_owned()))))
        }).collect();
        let mut iter = Self::withSamples(samples, Some(intervals), None, false, None);
        iter.activityGroups = Some(groups);
        iter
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

    pub(crate) fn setIncludeNs(&mut self, enabled: bool) {
        self.includeNs = enabled;
    }

    fn flushBefore(
        &mut self,
        start: i64,
        emit: &mut impl FnMut(LocusWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        while self
            .pending
            .first_key_value()
            .is_some_and(|(&p, _)| i64::from(p) < start)
        {
            let Some((pos, mut elements)) = self.pending.pop_first() else {
                break;
            };
            if self.includeNs {
                if let Some(spans) = self.skips.remove(&pos) {
                    for (until, element) in spans {
                        if pos < until {
                            self.pending.entry(pos + 1).or_default();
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
            if self.samples.len() > 1 {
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

    pub(crate) fn recyclePileup(&mut self, mut elements: Vec<PileupElement>) {
        if elements.capacity() == 0 { return; }
        if let Some(pool) = &mut self.recycled {
            // A transferred vector leaves an empty placeholder. Return the
            // original storage only after its consumer releases the pileup.
            if elements.capacity() <= 256 && pool.len() < 64 {
                elements.clear();
                pool.push(elements);
            }
        }
    }

    pub(crate) fn sampleCount(&self) -> usize {
        self.samples.len().max(1)
    }

    pub(crate) fn sampleIndex(&self, read: &SAMRecord) -> HtsResult<usize> {
        Ok(self.sampleInfo(read)?.1)
    }

    fn sampleInfo<'r>(&self, read: &'r SAMRecord) -> HtsResult<(Option<&'r str>, usize)> {
        if self.samples.len() <= 1 {
            return Ok((None, 0));
        }
        let rg = read.getReadGroup().map_err(|e| Failure(3, e.to_string()))?;
        let name = rg.and_then(|rg| rg.getSample());
        let index = self.samples.get(name.unwrap_or(""))
            .ok_or_else(|| Failure(3, "Missing sample in reads header".into()))?;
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
        #[cfg(not(feature = "htsjdk-jni"))]
        let mut activity = None;
        let (group, sample) = if let Some(groups) = &self.readGroups {
            let rg = read.getReadGroup().map_err(|e| Failure(3, e.to_string()))?;
            match rg.and_then(|r| r.getReadGroupId()).and_then(|id| groups.get(id)) {
                Some(&(i, sample)) => (Some(i), sample),
                None => (None, self.sampleIndex(read)?),
            }
        } else {
            #[cfg(not(feature = "htsjdk-jni"))]
            if let Some(groups) = &self.activityGroups {
                // SamplePartitioner validates the RG before HC's later
                // single-sample shortcut in splitContextBySampleName.
                if self.samples.is_empty() {
                    return Err(Failure(3, "java.lang.IllegalArgumentException: samples list must not be empty".into()));
                }
                let id = crate::read_walker_native::library::read_group(read)?;
                let (index, sample) = id.and_then(|id| groups.get(id)).ok_or_else(|| {
                    Failure(3, concat!(
                        "java.lang.IllegalStateException: Offered read with sample name null to SamplePartitioner ",
                        "but this sample wasn't provided as one of possible samples at construction"
                    ).into())
                })?;
                activity = Some(Box::new(crate::locus_read_native::ActivityRead::fromView(
                    read, sample.clone().map(std::borrow::Cow::Owned),
                )?));
                (None, *index)
            } else {
                (None, self.sampleIndex(read)?)
            }
            #[cfg(feature = "htsjdk-jni")]
            (None, self.sampleIndex(read)?)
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
        #[cfg(not(feature = "htsjdk-jni"))]
        let retain = retain || activity.is_some();
        let details = retain.then(|| {
            Rc::new(ReadDetails {
                group,
                #[cfg(not(feature = "htsjdk-jni"))]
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
        let full = [(1, i32::MAX)];
        let ranges = match &self.intervals {
            Some(byContig) => byContig.get(name).map(Vec::as_slice).unwrap_or_default(),
            None => &full[..],
        };
        let mut region = ranges.partition_point(|&(_, end)| end < start);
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
                                    read: details.clone(),
                                };
                                self.pending.entry(lo).or_default();
                                self.skips.entry(lo).or_default().push((hi, element));
                            }
                            if to > last {
                                break;
                            }
                            region += 1;
                            continue;
                        }
                        let make = |locus: i32| -> HtsResult<PileupElement> {
                            let i = if deletion {
                                offset - 1
                            } else {
                                offset + (locus - pos)
                            };
                            let bounds = |len: usize| {
                                Failure(3,format!(
                                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {len}"))
                            };
                            let (base, quality) = if deletion {
                                (b'D', 16)
                            } else {
                                (
                                    *bases.get(i as usize).ok_or_else(|| bounds(bases.len()))?,
                                    *quals.get(i as usize).ok_or_else(|| bounds(quals.len()))?,
                                )
                            };
                            Ok(PileupElement {
                                sample,
                                base,
                                quality,
                                deletion,
                                reverse,
                                mappingQuality: read.getMappingQuality() as u8,
                                offset: i,
                                fragmentLength: read.getInferredInsertSize(),
                                read: details.clone(),
                            })
                        };
                        let mut loci = pos.max(from)..=last.min(to);
                        if self.recycled.is_some() && !loci.is_empty() {
                            // An aligned run usually overlaps a populated prefix.
                            // Seek once, stopping at the first gap. The sparse
                            // suffix uses ordinary lookups, including skipped
                            // adaptor bases and spliced alignments.
                            for (&locus, pileup) in self.pending.range_mut(loci.clone()) {
                                if *loci.start() != locus { break; }
                                loci.next();
                                if !isBaseInsideAdaptor(read, boundary, locus) {
                                    pileup.push(make(locus)?);
                                }
                            }
                        }
                        for locus in loci {
                            if isBaseInsideAdaptor(read, boundary, locus) { continue; }
                            let element = make(locus)?;
                            self.pending.entry(locus).or_insert_with(|| {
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
