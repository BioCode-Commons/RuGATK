//! The state iterator creates empty regions. Reads are assigned separately.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    simple_interval::SimpleInterval,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::{marker::PhantomData, sync::Arc};
pub struct AssemblyRegion<A = SimpleInterval, R = SimpleInterval> {
    header: Arc<SAMFileHeader>,
    activeSpan: SimpleInterval,
    paddedSpan: SimpleInterval,
    isActive: bool,
    contexts: PhantomData<(A, R)>,
}
impl<A, R> AssemblyRegion<A, R> {
    pub fn newWithContexts(
        activeSpan: SimpleInterval,
        isActive: bool,
        padding: i32,
        header: Arc<SAMFileHeader>,
    ) -> HtsResult<Self> {
        let length = header
            .getSequence(activeSpan.getContig())
            .ok_or_else(|| {
                Failure(
                    3,
                    format!(
                        "java.lang.IllegalArgumentException: unknown contig id {}",
                        activeSpan.getContig()
                    ),
                )
            })?
            .getSequenceLength();
        let paddedSpan = activeSpan
            .expandWithinContig(padding, length)
            .map_err(|e| Failure(3, e.to_string()))?
            .ok_or_else(|| {
                Failure(
                    3,
                    "java.lang.IllegalArgumentException: paddedSpan cannot be null".into(),
                )
            })?;
        Ok(Self {
            header,
            activeSpan,
            paddedSpan,
            isActive,
            contexts: PhantomData,
        })
    }
    pub fn getHeader(&self) -> &SAMFileHeader {
        &self.header
    }
    pub fn isActive(&self) -> bool {
        self.isActive
    }
    pub fn getSpan(&self) -> &SimpleInterval {
        &self.activeSpan
    }
    pub fn getPaddedSpan(&self) -> &SimpleInterval {
        &self.paddedSpan
    }
}

/// Locus data retained only when the caller requested pileups.
pub struct RegionAlignmentContext {
    pub interval: SimpleInterval,
    pub(crate) elements: Vec<crate::locus_walker_context::PileupElement>,
}
impl RegionAlignmentContext {
    pub fn getBasePileup(
        &self,
    ) -> impl ExactSizeIterator<Item = crate::assembly_region_evaluator::PileupElement<'_>> {
        self.elements
            .iter()
            .map(crate::assembly_region_evaluator::PileupElement)
    }
}
pub type RegionAlignmentData =
    crate::alignment_and_reference_context::AlignmentData<RegionAlignmentContext, SimpleInterval>;

/// Partition-backed regions borrow records. A streaming walker owns each
/// decoded record once, sharing it with overlapping regions until it leaves
/// the read cache and the last padded region has finished.
pub type AssemblyRegionWithReads<'a> = ReadBackedAssemblyRegion<&'a SAMRecord>;
pub struct ReadBackedAssemblyRegion<R> {
    region: AssemblyRegion,
    alignmentData: Vec<RegionAlignmentData>,
    reads: Vec<R>,
}
impl<R> std::ops::Deref for ReadBackedAssemblyRegion<R> {
    type Target = AssemblyRegion;
    fn deref(&self) -> &Self::Target {
        &self.region
    }
}
impl<R: std::ops::Deref<Target = SAMRecord>> ReadBackedAssemblyRegion<R> {
    pub(crate) fn new(region: AssemblyRegion) -> Self {
        Self {
            region,
            reads: Vec::new(),
            alignmentData: Vec::new(),
        }
    }
    pub(crate) fn addAll(
        &mut self,
        reads: impl IntoIterator<Item = HtsResult<R>>,
    ) -> HtsResult<()> {
        for read in reads {
            self.add(read?)?;
        }
        Ok(())
    }
    pub(crate) fn add(&mut self, read: R) -> HtsResult<()> {
        use crate::activity_profile_state::invalid;
        let start = read.getAlignmentStart();
        let contig = read.getReferenceName();
        let end = read
            .getAlignmentEnd()
            .map_err(|e| Failure(3, e.to_string()))?;
        let padded = self.getPaddedSpan();
        if contig != padded.getContig() || start > padded.getEnd() || end < padded.getStart() {
            return Err(invalid(format!("Read location {contig}:{start}-{end} doesn't overlap with active region padded span {padded}")));
        }
        self.addOverlapping(read)
    }
    /// The iterator has already checked contig, start and alignment end
    /// against this padded span. Preserve the separate ordering checks.
    pub(crate) fn addOverlapping(&mut self, read: R) -> HtsResult<()> {
        use crate::{
            activity_profile_state::invalid, positional_downsampler_native::commonToString,
        };
        if let Some(last) = self.reads.last() {
            let contig = read.getReferenceName();
            let start = read.getAlignmentStart();
            if last.getReferenceName() != contig {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion not on the same contig as other reads: lastRead {} attempting to add {}",commonToString(last)?,commonToString(&read)?)));
            }
            if start < last.getAlignmentStart() {
                return Err(invalid(format!("Attempting to add a read to ActiveRegion out of order w.r.t. other reads: lastRead {} at {} attempting to add {} at {start}",commonToString(last)?,last.getAlignmentStart(),commonToString(&read)?)));
            }
        }
        self.reads.push(read);
        Ok(())
    }
    pub fn setIsActive(&mut self, value: bool) {
        self.region.isActive = value;
    }
    pub fn getReads(&self) -> &[R] {
        &self.reads
    }
    /// Transfer the read view to an ordinary caller that does not retain
    /// pileups. This permits sample selection before copying mutable reads.
    pub(crate) fn intoRegionAndReads(
        self,
    ) -> (AssemblyRegion, Vec<R>) {
        (self.region, self.reads)
    }
    pub fn size(&self) -> usize {
        self.reads.len()
    }
    pub fn getAlignmentData(&self) -> &[RegionAlignmentData] {
        &self.alignmentData
    }
    pub fn addAllAlignmentData(&mut self, data: impl IntoIterator<Item = RegionAlignmentData>) {
        self.alignmentData.extend(data);
    }
    /// Consume the handles while retaining region coordinates for progress.
    pub fn takeReads(&mut self) -> Vec<R> {
        std::mem::take(&mut self.reads)
    }
    pub fn clearReads(&mut self) {
        self.reads.clear()
    }
}

/// A region may own its read records or refer to the records in the state
/// iterator. Trimming uses the same implementation for either storage form.
impl<R: std::ops::Deref<Target = SAMRecord>> ReadBackedAssemblyRegion<R> {
    pub fn asTrimInput(&self) -> trim::AssemblyRegion<'_, R> {
        trim::AssemblyRegion {
            activeSpan: self.getSpan(),
            paddedSpan: self.getPaddedSpan(),
            isActive: self.isActive(),
            header: self.getHeader(),
            reads: self.getReads(),
        }
    }
}

pub mod trim {
    //! Trim projection of an HC assembly region. Input is the primary mapped
    //! track, since trim never transfers the pileup track or the finalized flag.
    #![allow(non_snake_case)]

    use crate::{
        failure::{Failure, HtsResult},
        queryname_sam::{exception, sam_error},
        read_clipper_native::ReadClipper,
        read_coordinate_comparator_native::ReadCoordinateComparator,
        read_walker_native::mapped,
        simple_interval::{with_dictionary, IntervalError, SimpleInterval},
    };
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
    use std::borrow::Cow;

    pub struct AssemblyRegion<'a, R = SAMRecord> {
        pub activeSpan: &'a SimpleInterval,
        pub paddedSpan: &'a SimpleInterval,
        pub isActive: bool,
        pub header: &'a SAMFileHeader,
        pub reads: &'a [R],
    }

    /// Java retains the same read object when hardClipToRegion needs no
    /// clipping. The borrowed records stay shared until a mutable projection
    /// explicitly requests an owned record.
    pub struct TrimmedRegion<'a> {
        pub activeSpan: SimpleInterval,
        pub paddedSpan: SimpleInterval,
        pub isActive: bool,
        pub header: &'a SAMFileHeader,
        pub reads: Vec<Cow<'a, SAMRecord>>,
    }

    fn interval(e: IntervalError) -> Failure {
        Failure(3, e.to_string())
    }
    fn invalid(msg: &str) -> Failure {
        exception("java.lang.IllegalArgumentException", msg)
    }

    impl<'a, R: std::borrow::Borrow<SAMRecord>> AssemblyRegion<'a, R> {
        pub fn trim(&self, span: &SimpleInterval, padding: i32) -> HtsResult<TrimmedRegion<'a>> {
            if padding < 0 {
                return Err(invalid("the padding size must be 0 or greater"));
            }
            let dictionary = self.header.getSequenceDictionary();
            let padded = with_dictionary::expandWithinContig(
                span,
                padding,
                Some(&|name| dictionary.getSequence(name).map(|c| c.getSequenceLength())),
            )
            .map_err(interval)?
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalArgumentException",
                    "Active region padded span cannot be null",
                )
            })?;
            self.trimWithPaddedSpan(span, &padded)
        }

        pub fn trimWithPaddedSpan(
            &self,
            span: &SimpleInterval,
            padded: &SimpleInterval,
        ) -> HtsResult<TrimmedRegion<'a>> {
            if !padded.contains(Some(span)) {
                return Err(invalid(
                    "The requested padded span must fully contain the requested span",
                ));
            }
            let activeSpan = self.activeSpan.intersect(Some(span)).map_err(interval)?;
            let paddedSpan = self.paddedSpan.intersect(Some(padded)).map_err(interval)?;
            if !paddedSpan.contains(Some(&activeSpan)) {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    "Padded span must contain active span.",
                ));
            }
            let left = paddedSpan.getStart();
            let right = paddedSpan.getEnd();
            let mut reads = Vec::with_capacity(self.reads.len());
            for read in self.reads {
                let read: &SAMRecord = read.borrow();
                let mut clipped = Cow::Borrowed(read);
                let start = read.getAlignmentStart();
                let end = read.getAlignmentEnd().map_err(sam_error)?;
                if start < left || end > right || end < left || start > right {
                    // Keep the empty-read path, including RG decoding, even
                    // when this read cannot be part of the final output.
                    ReadClipper::hardClipToRegion(clipped.to_mut(), left, right)?;
                }
                if clipped.getReadLength() != 0
                    && mapped(&clipped)
                    && clipped.getReferenceName() == paddedSpan.getContig()
                    && clipped.getAlignmentStart() <= right
                    && clipped.getAlignmentEnd().map_err(sam_error)? >= left
                {
                    reads.push(clipped);
                }
            }
            // The overlap gate above and this stable coordinate sort establish
            // the constraints enforced by AssemblyRegion.addAll.
            let comparator = ReadCoordinateComparator {
                header: self.header,
            };
            reads.sort_by(|a, b| comparator.compare(a, b));
            Ok(TrimmedRegion {
                activeSpan,
                paddedSpan,
                isActive: self.isActive,
                header: self.header,
                reads,
            })
        }
    }
}

/// Region spans use one-based closed coordinates. Keep the caller's
/// padded span separate from the additional FASTA window for assembly.
pub(crate) fn referenceWindow(
    referenceReader: &crate::reference_context_native::ReferenceContext,
    padding: i32,
    genomeLoc: &SimpleInterval,
) -> HtsResult<SimpleInterval> {
    let contig = genomeLoc.getContig();
    let dictionary = referenceReader.getSequenceDictionary()?;
    let sequence = dictionary.getSequence(contig).ok_or_else(|| {
        let names = dictionary
            .getSequences()
            .iter()
            .map(|s| s.getSequenceName().unwrap_or_default())
            .collect::<Vec<_>>();
        Failure(2, format!(
            "Contig: {contig} not found in reference dictionary.\nPlease check that you are using a compatible reference for your data.\nReference Contigs: [{}]",
            names.join(", ")
        ))
    })?;
    let left = genomeLoc.getStart().wrapping_sub(padding).max(1);
    let right = genomeLoc.getEnd().wrapping_add(padding).min(sequence.getSequenceLength());
    SimpleInterval::new(Some(contig), left, right).map_err(|e| Failure(3, e.to_string()))
}

pub fn getReference<'r>(
    referenceReader: &'r mut crate::reference_context_native::ReferenceContext,
    padding: i32,
    genomeLoc: &SimpleInterval,
) -> HtsResult<std::borrow::Cow<'r, [u8]>> {
    if padding < 0 {
        return Err(crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException",
            format!("padding must be a positive integer but got {padding}"),
        ));
    }
    let window = referenceWindow(referenceReader, padding, genomeLoc)?;
    referenceReader.getWindowBases(window.getContig(), window.getStart(), window.getEnd())
}

impl<A, R> AssemblyRegion<A, R> {
    pub fn getAssemblyRegionReference<'r>(
        &self,
        referenceReader: &'r mut crate::reference_context_native::ReferenceContext,
        padding: i32,
    ) -> HtsResult<std::borrow::Cow<'r, [u8]>> {
        getReference(referenceReader, padding, self.getPaddedSpan())
    }
}
