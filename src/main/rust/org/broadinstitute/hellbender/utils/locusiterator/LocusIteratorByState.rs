//! Position-ordered pileup traversal over HTSJDK records. Only active
//! reads and reads at the next alignment start are retained.
#![allow(non_snake_case)]
use crate::interval_alignment_context_iterator::IntervalAlignmentContextIterator;
use crate::interval_overlapping_iterator::IntervalOverlappingIterator;
use crate::{
    alignment_context_iterator_builder::samplesFromHeader,
    cigar_utils::CigarElement,
    gatk_tool::TraversalBounds,
    instance_method::invoke,
    libs_downsampling_info::LIBSDownsamplingInfo,
    pileup_element::{CigarIndexError, PileupRead, PileupReadBases, PileupReadQualities},
    read_pileup::ReadPileup,
    read_state_manager::ReadStateManager,
    read_utils::getAdaptorBoundary,
    reference_types::{Failure, HtsResult},
    sam_record_read::{Methods, ReadData},
};
use jni::{
    objects::{GlobalRef, JObject, JString},
    JNIEnv,
};

#[derive(Clone)]
pub struct LocusRead {
    pub(crate) name: String,
    pub(crate) contig: String,
    pub(crate) start: i32,
    pub(crate) end: i32,
    pub(crate) bases: Vec<u8>,
    pub(crate) cigar: Vec<CigarElement>,
    pub(crate) fragmentLength: i32,
    pub(crate) adaptor: i32,
    sample: Option<String>,
    pub(crate) quals: Vec<u8>,
    mapq: i32,
    flags: i32,
    // Position of this read in PileupReadErrorCorrector's unmodified copy
    // list. Names and alignment coordinates are not unique identities.
    pub(crate) correctionIndex: i32,
    #[cfg(feature = "jdk-math")]
    pub(crate) confidence: Option<std::rc::Rc<crate::reference_confidence_model::ReferenceRead>>,
}
impl PileupRead for LocusRead {
    fn numCigarElements(&self) -> i32 {
        self.cigar.len() as i32
    }
    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError> {
        self.cigar.as_slice().getCigarElement(index)
    }
}
impl PileupReadBases for LocusRead {
    fn getBase(&self, offset: i32) -> Result<u8, CigarIndexError> {
        self.bases
            .get(offset as usize)
            .copied()
            .ok_or(CigarIndexError {
                index: offset,
                size: self.bases.len(),
            })
    }
}
impl PileupReadQualities for LocusRead {
    fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError> {
        self.getBaseQuality(offset)
    }
}
impl LocusRead {
    pub fn getSampleName(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    pub fn getName(&self) -> &str {
        &self.name
    }
    pub fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError> {
        self.quals
            .get(offset as usize)
            .map(|q| *q as i8)
            .ok_or(CigarIndexError {
                index: offset,
                size: self.quals.len(),
            })
    }
    pub fn getMappingQuality(&self) -> i32 {
        self.mapq
    }
    pub fn isReverseStrand(&self) -> bool {
        self.flags & 16 != 0
    }
    pub fn isFirstOfPair(&self) -> bool {
        self.flags & 65 == 65
    }
    pub(crate) fn fromRecord<const KEEP_QUALITIES: bool>(
        read: &mut ReadData,
        header: &JObject,
    ) -> HtsResult<Option<Self>> {
        let group = read.getSAMReadGroupRecord(header)?;
        let sample = if group.is_null() {
            None
        } else {
            let s = invoke!(read.env, &group, "getSample", "()Ljava/lang/String;", &[])?.l()?;
            if s.is_null() {
                None
            } else {
                Some(read.readString(&JString::from(s))?.into())
            }
        };
        let contig = read.getContig()?;
        if contig.is_null() {
            return Ok(None);
        }
        let contig = read.readString(&JString::from(contig))?.into();
        let name = invoke!(
            read.env,
            &read.obj,
            "getReadName",
            "()Ljava/lang/String;",
            &[]
        )?
        .l()?;
        let name = read.readString(&JString::from(name))?.into();
        let fragmentLength = read.getFragmentLength()?;
        let adaptor = getAdaptorBoundary(read, fragmentLength)?;
        let cigar = read.getCigarElementsWith(|op, length| {
            let operator = if op == "EQ" { b'=' } else { op.as_bytes()[0] };
            CigarElement {
                operator,
                length,
                consumes_read_bases: matches!(operator, b'M' | b'=' | b'X' | b'I' | b'S'),
                consumes_reference_bases: matches!(operator, b'M' | b'=' | b'X' | b'D' | b'N'),
            }
        })?;
        Ok(Some(Self {
            name,
            sample,
            contig,
            cigar,
            fragmentLength,
            adaptor,
            flags: read.flags(),
            correctionIndex: -1,
            #[cfg(feature = "jdk-math")]
            confidence: None,
            mapq: read.mappingQualityValue()?,
            start: read.getStart()?,
            end: read.getEnd()?,
            bases: read.getBasesNoCopy()?,
            // Read filters already ran against the complete HTSJDK record.
            // A bases-only consumer does not need its own copy of the quality array.
            quals: if KEEP_QUALITIES {
                read.getBaseQualitiesNoCopy()?
            } else {
                Vec::new()
            },
        }))
    }
}

pub struct LocusIteratorByState {
    header: GlobalRef,
    readStates: ReadStateManager,
    pub(crate) intervals: Option<IntervalOverlappingIterator>,
    pub(crate) emptyLoci: Option<IntervalAlignmentContextIterator>,
    includeReadsWithDeletionAtLoci: bool,
    includeReadsWithNsAtLoci: bool,
    methods: Option<std::rc::Rc<Methods>>,
}
impl LocusIteratorByState {
    pub const NO_DOWNSAMPLING: LIBSDownsamplingInfo = LIBSDownsamplingInfo::NO_DOWNSAMPLING;
    pub fn new(
        env: &mut JNIEnv,
        header: &JObject,
        max_depth_per_sample: i32,
        bounds: Option<&TraversalBounds>,
    ) -> HtsResult<Self> {
        let info = if max_depth_per_sample == 0 {
            Self::NO_DOWNSAMPLING
        } else {
            LIBSDownsamplingInfo::new(true, max_depth_per_sample)?
        };
        Self::withDownsamplingInfo(env, header, info, bounds)
    }
    pub(crate) fn withDownsamplingInfo(
        env: &mut JNIEnv,
        header: &JObject,
        info: LIBSDownsamplingInfo,
        bounds: Option<&TraversalBounds>,
    ) -> HtsResult<Self> {
        let samples = samplesFromHeader(env, header)?;
        Self::withSamples(env, header, info, bounds, samples)
    }

    pub(crate) fn withSamples(
        env: &mut JNIEnv,
        header: &JObject,
        info: LIBSDownsamplingInfo,
        bounds: Option<&TraversalBounds>,
        samples: Vec<Option<String>>,
    ) -> HtsResult<Self> {
        let intervals = bounds.map(IntervalOverlappingIterator::new);
        Ok(Self {
            header: env.new_global_ref(header)?,
            readStates: ReadStateManager::new(samples, info)?,
            intervals,
            emptyLoci: None,
            includeReadsWithDeletionAtLoci: true,
            includeReadsWithNsAtLoci: false,
            methods: None,
        })
    }
    pub fn exhausted(&self) -> bool {
        self.intervals.as_ref().is_some_and(|it| it.exhausted)
            || self
                .emptyLoci
                .as_ref()
                .is_some_and(IntervalAlignmentContextIterator::exhausted)
    }
    pub fn setIncludeDeletions(&mut self, value: bool) {
        self.includeReadsWithDeletionAtLoci = value;
    }
    pub fn setIncludeNs(&mut self, value: bool) {
        self.includeReadsWithNsAtLoci = value;
    }
    /// Accept an already filtered HTSJDK record from a caller without ReadData.
    pub fn pushSAMRecord(
        &mut self,
        env: &mut JNIEnv,
        record: &JObject,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.methods.is_none() {
            self.methods = Some(std::rc::Rc::new(Methods::new(env)?));
        }
        let methods = self
            .methods
            .as_ref()
            .expect("initialized SAM bindings")
            .clone();
        env.with_local_frame(48, |env| {
            let record = env.new_local_ref(record)?;
            let mut read = ReadData::new(env, &methods, record)?;
            self.push::<true>(&mut read, apply)
        })
    }
    pub(crate) fn push<const KEEP_QUALITIES: bool>(
        &mut self,
        read: &mut ReadData,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        if self.exhausted() {
            return Ok(());
        }
        let Some(record) = LocusRead::fromRecord::<KEEP_QUALITIES>(read, self.header.as_obj())? else {
            // For unmapped reads GATKRead.getStart() is 0. The left-hand test in
            // readStartsAtCurrentPosition fails until the active pileups are drained.
            self.readStates.collectPendingReads(read.env)?;
            self.advance(read.env, None, apply)?;
            if self.exhausted() {
                return Ok(());
            }
            return Err(self.missingContig());
        };
        self.pushLocusRead(read.env, record, apply)
    }

    pub(crate) fn pushLocusRead(
        &mut self,
        env: &mut JNIEnv,
        record: LocusRead,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.pushLocusReadUntil(env, record, i32::MAX, apply)
            .map(|_| ())
    }

    pub(crate) fn pushLocusReadUntil(
        &mut self,
        env: &mut JNIEnv,
        record: LocusRead,
        end: i32,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<bool> {
        self.pushLocusReadUntilWith(env, record, end, apply, &mut |_| {})
    }
    pub(crate) fn pushLocusReadUntilWith(
        &mut self,
        env: &mut JNIEnv,
        record: LocusRead,
        end: i32,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
        retain: &mut impl FnMut(&std::rc::Rc<LocusRead>),
    ) -> HtsResult<bool> {
        if !self
            .readStates
            .readStartsAtCurrentPosition(&record.contig, record.start)
        {
            self.readStates.collectPendingReadsWith(env, retain)?;
            let next = (&*record.contig, record.start);
            if self.advanceUntil(env, |c, p| next == (c, p), end, apply)? || self.exhausted() {
                return Ok(true);
            }
        }
        self.readStates.submitRead(env, record)?;
        Ok(false)
    }

    /// Only for the unbounded, single-sample LIBS in getPileupsOverReference.
    /// A changed start lets us advance before unpacking the next read. At
    /// equality the actual read must still be checked for contig membership.
    #[cfg(feature = "jdk-math")]
    pub(crate) fn advanceReference(
        &mut self,
        env: &mut JNIEnv,
        nextStart: Option<i32>,
        end: i32,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<bool> {
        self.readStates.collectPendingReads(env)?;
        self.advanceUntil(env, |_, pos| nextStart == Some(pos), end, apply)
    }

    #[cold]
    pub(crate) fn missingContig(&self) -> Failure {
        use crate::java_stack_trace::{CallerScope, Site};
        const STATES: &str = "org.broadinstitute.hellbender.utils.locusiterator.ReadStateManager";
        const LIBS: &str = "org.broadinstitute.hellbender.utils.locusiterator.LocusIteratorByState";
        const INTERVALS: &str =
            "org.broadinstitute.hellbender.utils.iterators.IntervalOverlappingIterator";
        const BUILDER: &str =
            "org.broadinstitute.hellbender.utils.locusiterator.AlignmentContextIteratorBuilder";
        const WALKER: &str = "org.broadinstitute.hellbender.engine.LocusWalker";
        let mut frames = vec![
            Site::new(
                STATES,
                "readStartsAtCurrentPosition",
                "ReadStateManager.java",
                117,
            ),
            Site::new(STATES, "collectPendingReads", "ReadStateManager.java", 144),
            Site::new(
                LIBS,
                "lazyLoadNextAlignmentContext",
                "LocusIteratorByState.java",
                287,
            ),
            Site::new(LIBS, "hasNext", "LocusIteratorByState.java", 224),
        ];
        // The interval iterator prefetches in its constructor and on next(),
        // before entering the traversal lambda.
        let mut outer = CallerScope::frames().into_iter().peekable();
        outer.next_if(|s| s.class == WALKER && s.method == "lambda$traverse$0");
        if let Some(iter) = &self.emptyLoci {
            iter.sourceFrames(&mut frames);
        } else if self.intervals.is_none() {
            // With no wrapper, LIBS.hasNext is called directly from the loop condition.
            if let Some(mut caller) = outer.next_if(|s| s.method == "forEachRemaining") {
                caller.line = 132;
                frames.push(caller);
            }
        } else {
            let interval = |method, line| {
                Site::new(INTERVALS, method, "IntervalOverlappingIterator.java", line)
            };
            frames.push(interval(
                "advance",
                if self.intervals.as_ref().is_some_and(|it| it.skipping) {
                    89
                } else {
                    75
                },
            ));
            if self
                .intervals
                .as_ref()
                .is_some_and(IntervalOverlappingIterator::hasNext)
            {
                frames.extend([interval("next", 66), interval("next", 19)]);
            } else {
                frames.push(interval("<init>", 52));
                frames.push(Site::new(
                    BUILDER,
                    "createAlignmentContextIterator",
                    "AlignmentContextIteratorBuilder.java",
                    120,
                ));
                frames.push(Site::new(
                    BUILDER,
                    "build",
                    "AlignmentContextIteratorBuilder.java",
                    71,
                ));
                if outer.next_if(|s| s.method == "forEachRemaining").is_some()
                    && outer
                        .next_if(|s| s.class == WALKER && s.method == "traverse")
                        .is_some()
                {
                    frames.extend([
                        Site::new(
                            WALKER,
                            "getAlignmentContextIterator",
                            "LocusWalker.java",
                            182,
                        ),
                        Site::new(WALKER, "traverse", "LocusWalker.java", 149),
                    ]);
                }
            }
        }
        let error = Failure(3, r#"java.lang.NullPointerException: Cannot invoke "String.equals(Object)" because the return value of "org.broadinstitute.hellbender.utils.read.GATKRead.getContig()" is null"#.into());
        frames
            .into_iter()
            .chain(outer)
            .fold(error, |error, frame| frame.native(error))
    }
    pub fn finish(
        &mut self,
        env: &mut JNIEnv,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.finishWith(env, apply, &mut |_| {})
    }
    pub(crate) fn finishWith(
        &mut self,
        env: &mut JNIEnv,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
        retain: &mut impl FnMut(&std::rc::Rc<LocusRead>),
    ) -> HtsResult<()> {
        if self.exhausted() {
            return Ok(());
        }
        self.readStates.collectPendingReadsWith(env, retain)?;
        self.advance(env, None, apply)?;
        if let Some(iter) = &mut self.emptyLoci {
            iter.finish(env, apply)?;
        }
        if let Some(iter) = &mut self.intervals {
            iter.deliver(env, apply)?;
        }
        Ok(())
    }
    fn advance(
        &mut self,
        env: &mut JNIEnv,
        next: Option<(&str, i32)>,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.advanceUntil(env, |c, p| next == Some((c, p)), i32::MAX, apply)
            .map(|_| ())
    }

    /// Returns true if traversal ended rather than pausing for another read.
    fn advanceUntil(
        &mut self,
        env: &mut JNIEnv,
        atNext: impl Fn(&str, i32) -> bool,
        end: i32,
        apply: &mut impl FnMut(&mut JNIEnv, &str, i32, &ReadPileup<LocusRead>) -> HtsResult<()>,
    ) -> HtsResult<bool> {
        let Some(first) = self.readStates.getFirst() else {
            return Ok(false);
        };
        let contig = first.getContig().to_owned();
        let mut captured = Vec::new();
        while let Some(first) = self.readStates.getFirst() {
            let pos = first.getGenomePosition();
            if atNext(&contig, pos) {
                break;
            }
            let mut elements = Vec::new();
            for sample in &mut self.readStates.samples {
                for state in &mut sample.states {
                    let op = state.getCigarOperator();
                    let show = (self.includeReadsWithNsAtLoci || op != Some(b'N'))
                        && !state.dontIncludeReadInPileup(pos)
                        && (self.includeReadsWithDeletionAtLoci || op != Some(b'D'));
                    if self.intervals.is_some() || self.emptyLoci.is_some() {
                        if show {
                            state.checkPileupPosition()?;
                            captured.push(state.clone());
                        }
                        state.stepForwardOnGenome()?;
                    } else if let Some(element) = state.stepWithElement(show)? {
                        elements.push(element);
                    }
                }
            }
            // Java prefetches one more nonempty AlignmentContext even at
            // the last requested position. Step every state before stopping.
            let prefetched = pos > end && !elements.is_empty();
            if let Some(iter) = &mut self.intervals {
                iter.advance(env, &mut captured, apply)?;
                if iter.exhausted {
                    return Ok(true);
                }
            } else if let Some(iter) = &mut self.emptyLoci {
                iter.advanceAlignmentContext(env, &mut captured, apply)?;
                if iter.exhausted() {
                    return Ok(true);
                }
            } else if !prefetched && !elements.is_empty() {
                env.with_local_frame(32, |env| {
                    apply(env, &contig, pos, &ReadPileup::new(&elements))
                })?;
            }
            for sample in &mut self.readStates.samples {
                sample.updateReadStates();
            }
            if prefetched {
                return Ok(true);
            }
        }
        Ok(false)
    }
}
