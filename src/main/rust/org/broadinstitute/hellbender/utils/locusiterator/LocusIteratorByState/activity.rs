//! A live pre-assembly read shared between successive HC pileups. The SAM
//! record is recovered with its MZ tag when the read leaves the iterator.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::{operation, CigarElement},
    failure::HtsResult,
    pileup_based_alleles::{addMismatchPercentageToRead, attribute, DetectionRead},
    pileup_element::{
        CigarIndexError, PileupElement, PileupRead, PileupReadBases, PileupReadQualities,
    },
    queryname_sam::{exception, sam_error},
    read_pileup::SampleRead,
    read_walker_native::library::read_group,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMRecordBuffer};
use std::{
    borrow::Cow,
    cell::{Cell, RefCell},
};

pub struct LocusRead<'h, R = RefCell<SAMRecord>> {
    record: R,
    sample: Option<Cow<'h, str>>,
    name: String,
    cigar: Vec<CigarElement>,
    bases: Option<SAMRecordBuffer>,
    quals: Option<SAMRecordBuffer>,
}

// Activity pileups share one cursor per read. Its two fields are the
// CIGAR element index and that element's start relative to the alignment.
pub(crate) type ActivityRead<'h> = LocusRead<'h, Cell<(u32, i32)>>;

impl<'h> LocusRead<'h> {
    /// Use the merged header. The known single-sample shortcut intentionally
    /// does not inspect the read group. Qualities and bases share the original
    /// HTSJDK buffers. Only auxiliary tags can change through this view.
    pub fn fromRecord(
        read: SAMRecord,
        header: &'h SAMFileHeader,
        assumedSingleSample: Option<&'h str>,
    ) -> HtsResult<Self> {
        let sample = match assumedSingleSample {
            Some(sample) => Some(sample),
            None => header
                .getReadGroup(read_group(&read)?)
                .and_then(|group| group.getSample()),
        };
        let view = ActivityRead::fromView(&read, sample.map(Cow::Borrowed))?;
        Ok(Self {
            record: RefCell::new(read),
            sample: view.sample,
            name: view.name,
            cigar: view.cigar,
            bases: view.bases,
            quals: view.quals,
        })
    }

    pub fn intoRecord(self) -> SAMRecord {
        self.record.into_inner()
    }

    pub(crate) fn addMismatchPercentageToRead(
        &self,
        referenceBases: impl FnOnce(&SAMRecord) -> HtsResult<Vec<u8>>,
    ) -> HtsResult<()> {
        addMismatchPercentageToRead(&mut self.record.borrow_mut(), referenceBases)
    }
}

// A borrowed shard retains its SAM records. The read-only activity path
// needs only the shared base/quality buffers and CIGAR, never auxiliary tags.
impl<'h> LocusRead<'h, Cell<(u32, i32)>> {
    pub(crate) fn fromView(read: &SAMRecord, sample: Option<Cow<'h, str>>) -> HtsResult<Self> {
        let cigar = read
            .getCigar()
            .map_err(sam_error)?
            .getCigarElements()
            .iter()
            .map(|e| operation(e.getOperator().enumToCharacter(), e.getLength()))
            .collect();
        Ok(Self {
            name: read.getReadName().unwrap_or("null").to_owned(),
            sample,
            cigar,
            bases: read.getReadBasesBuffer(),
            quals: read.getBaseQualitiesBuffer(),
            record: Cell::new((0, 0)),
        })
    }

    pub(crate) fn atReferenceOffset(
        &self,
        offset: i32,
        referenceOffset: i32,
    ) -> HtsResult<PileupElement<'_, Self>> {
        // A single aligned run needs no cursor load. Keep the ordinary
        // edge-state error below for positions outside the alignment.
        if let [op] = self.cigar.as_slice() {
            if op.consumes_reference_bases && referenceOffset >= 0 && referenceOffset < op.length {
                return Ok(PileupElement::new(self, offset, op, 0, referenceOffset));
            }
        }
        let (cached, start) = self.record.get();
        // A repeated locus or a backward step within this element still
        // uses its start. Earlier offsets require the original prefix.
        let (mut i, mut remaining) = if referenceOffset >= start {
            (cached as usize, referenceOffset - start)
        } else {
            (0, referenceOffset)
        };
        let mut cacheable = referenceOffset >= 0;
        while let Some(op) = self.cigar.get(i) {
            if op.consumes_reference_bases {
                if remaining >= 0 && remaining < op.length {
                    // For a nonnegative prefix all skipped lengths fit in
                    // the requested offset, so this subtraction cannot wrap.
                    if i != cached as usize && cacheable && i <= u32::MAX as usize {
                        self.record.set((i as u32, referenceOffset - remaining));
                    }
                    return Ok(PileupElement::new(
                        self,
                        offset,
                        op,
                        i as i32,
                        remaining,
                    ));
                }
                // Preserve Java int subtraction even for a wrapped query.
                // Do not cache a prefix reached by wrapping arithmetic.
                cacheable &= op.length >= 0;
                remaining = remaining.wrapping_sub(op.length);
            }
            i += 1;
        }
        Err(exception(
            "java.lang.IllegalArgumentException",
            "Cannot make a pileup element from an edge alignment state",
        ))
    }
}

impl<R> LocusRead<'_, R> {
    pub fn pileupElement(
        &self,
        offset: i32,
        cigarIndex: i32,
        offsetInCigar: i32,
    ) -> Result<PileupElement<'_, Self>, CigarIndexError> {
        Ok(PileupElement::new(
            self,
            offset,
            self.getCigarElement(cigarIndex)?,
            cigarIndex,
            offsetInCigar,
        ))
    }
}

impl<R> PileupRead for LocusRead<'_, R> {
    fn numCigarElements(&self) -> i32 {
        self.cigar.len() as i32
    }
    fn getCigarElement(&self, index: i32) -> Result<&CigarElement, CigarIndexError> {
        self.cigar.as_slice().getCigarElement(index)
    }
}

impl<R> PileupReadBases for LocusRead<'_, R> {
    fn getBase(&self, offset: i32) -> Result<u8, CigarIndexError> {
        let bases = self
            .bases
            .as_ref()
            .map_or(&[][..], SAMRecordBuffer::as_slice);
        bases.get(offset as usize).copied().ok_or(CigarIndexError {
            index: offset,
            size: bases.len(),
        })
    }
}
impl<R> PileupReadQualities for LocusRead<'_, R> {
    fn getBaseQuality(&self, offset: i32) -> Result<i8, CigarIndexError> {
        let q = self
            .quals
            .as_ref()
            .map_or(&[][..], SAMRecordBuffer::as_slice);
        q.get(offset as usize)
            .map(|&x| x as i8)
            .ok_or(CigarIndexError {
                index: offset,
                size: q.len(),
            })
    }
}
impl<R> SampleRead for LocusRead<'_, R> {
    fn getSampleName(&self) -> Option<&str> {
        self.sample.as_deref()
    }
    fn getName(&self) -> &str {
        &self.name
    }
}

impl DetectionRead for LocusRead<'_> {
    fn getBases(&self) -> &[u8] {
        self.bases.as_ref().map_or(&[], SAMRecordBuffer::as_slice)
    }
    fn isProperlyPaired(&self) -> bool {
        self.record.borrow().getFlags() & 3 == 3
    }
    fn isSecondaryAlignment(&self) -> bool {
        self.record.borrow().isSecondaryAlignment()
    }
    fn hasSupplementaryTag(&self) -> HtsResult<bool> {
        self.record
            .borrow()
            .hasAttribute("SA")
            .map_err(|e| exception(e.className(), e))
    }
    fn getMismatchPercentage(&self) -> HtsResult<Option<i32>> {
        attribute(&self.record.borrow(), "MZ")
    }
    fn getFragmentLength(&self) -> i32 {
        self.record.borrow().getInferredInsertSize()
    }
}
