//! CIGAR cursor used to project one aligned record onto the reference.
#![allow(non_snake_case)]
use crate::{
    locus_iterator_by_state::LocusRead,
    pileup_element::PileupElement,
    read_utils::isBaseInsideAdaptor,
    reference_types::{Failure, HtsResult},
};

#[derive(Clone)]
pub struct AlignmentStateMachine {
    read: std::rc::Rc<LocusRead>,
    cursor: crate::alignment_cursor::Cursor,
}

impl AlignmentStateMachine {
    pub fn new(read: LocusRead) -> Self {
        Self {
            read: std::rc::Rc::new(read),
            cursor: crate::alignment_cursor::Cursor::new(),
        }
    }
    pub(crate) fn sharedRead(&self) -> &std::rc::Rc<LocusRead> {
        &self.read
    }
    pub fn getRead(&self) -> &LocusRead {
        &self.read
    }
    pub fn getContig(&self) -> &str {
        &self.read.contig
    }
    pub fn getReadOffset(&self) -> i32 {
        self.cursor.readOffset
    }
    pub fn getGenomeOffset(&self) -> i32 {
        self.cursor.genomeOffset
    }
    pub fn getGenomePosition(&self) -> i32 {
        self.read.start.wrapping_add(self.cursor.genomeOffset)
    }
    pub fn getCurrentCigarElementOffset(&self) -> i32 {
        self.cursor.currentCigarElementOffset
    }
    pub fn getOffsetIntoCurrentCigarElement(&self) -> i32 {
        self.cursor.offsetIntoCurrentCigarElement
    }
    pub fn isLeftEdge(&self) -> bool {
        self.cursor.readOffset == -1
    }
    pub fn isRightEdge(&self) -> bool {
        self.cursor.readOffset == self.read.bases.len() as i32
    }
    pub fn getCigarOperator(&self) -> Option<u8> {
        self.read
            .cigar
            .get(self.cursor.currentCigarElementOffset as usize)
            .map(|c| c.operator)
    }
    pub fn stepForwardOnGenome(&mut self) -> HtsResult<Option<u8>> {
        let r = &self.read;
        self.cursor
            .stepForwardOnGenome(&r.cigar, r.bases.len() as i32, |edge| {
                crate::alignment_cursor::malformed(
                    &r.name, &r.contig, r.start, r.end, &r.cigar, edge,
                )
            })
    }
    pub fn makePileupElement(&self) -> HtsResult<PileupElement<'_, LocusRead>> {
        self.checkPileupPosition()?;
        Ok(self.pileupAtCursor())
    }
    pub(crate) fn checkPileupPosition(&self) -> HtsResult<()> {
        if self.isLeftEdge() || self.isRightEdge() {
            return Err(Failure(3,"java.lang.IllegalStateException: Cannot make a pileup element from an edge alignment state".into()));
        }
        Ok(())
    }
    /// Build from a cursor checked at capture, before the source advanced.
    pub(crate) fn pileupAtCursor(&self) -> PileupElement<'_, LocusRead> {
        let element = &self.read.cigar[self.cursor.currentCigarElementOffset as usize];
        PileupElement::new(
            self.read.as_ref(),
            self.cursor.readOffset,
            element,
            self.cursor.currentCigarElementOffset,
            self.cursor.offsetIntoCurrentCigarElement,
        )
    }
    pub(crate) fn dontIncludeReadInPileup(&self, pos: i32) -> bool {
        isBaseInsideAdaptor(
            self.read.adaptor,
            self.read.fragmentLength,
            self.read.isReverseStrand(),
            pos.into(),
        )
    }
}

impl AlignmentStateMachine {
    /// The caller needs the pre-step offsets even when advancing removes
    /// this read. Keep the owned record alive until delivery finishes.
    pub(crate) fn stepWithElement(
        &mut self,
        show: bool,
    ) -> HtsResult<Option<PileupElement<'_, LocusRead>>> {
        let previous = if show {
            let current = self.makePileupElement()?;
            Some((
                current.getOffset(),
                current.getCurrentCigarOffset(),
                current.getOffsetInCurrentCigar(),
            ))
        } else {
            None
        };
        self.stepForwardOnGenome()?;
        Ok(previous.map(|(offset, index, within)| {
            PileupElement::new(
                self.read.as_ref(),
                offset,
                &self.read.cigar[index as usize],
                index,
                within,
            )
        }))
    }
}
