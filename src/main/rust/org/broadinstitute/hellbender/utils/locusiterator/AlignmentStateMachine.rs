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
    currentCigarElementOffset: i32,
    readOffset: i32,
    genomeOffset: i32,
    offsetIntoCurrentCigarElement: i32,
}

impl AlignmentStateMachine {
    pub fn new(read: LocusRead) -> Self {
        Self {
            read: std::rc::Rc::new(read),
            currentCigarElementOffset: -1,
            readOffset: -1,
            genomeOffset: -1,
            offsetIntoCurrentCigarElement: -1,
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
        self.readOffset
    }
    pub fn getGenomeOffset(&self) -> i32 {
        self.genomeOffset
    }
    pub fn getGenomePosition(&self) -> i32 {
        self.read.start.wrapping_add(self.genomeOffset)
    }
    pub fn getCurrentCigarElementOffset(&self) -> i32 {
        self.currentCigarElementOffset
    }
    pub fn getOffsetIntoCurrentCigarElement(&self) -> i32 {
        self.offsetIntoCurrentCigarElement
    }
    pub fn isLeftEdge(&self) -> bool {
        self.readOffset == -1
    }
    pub fn isRightEdge(&self) -> bool {
        self.readOffset == self.read.bases.len() as i32
    }
    pub fn getCigarOperator(&self) -> Option<u8> {
        self.read
            .cigar
            .get(self.currentCigarElementOffset as usize)
            .map(|c| c.operator)
    }
    fn malformed(&self, edge: &str) -> Failure {
        let r = &self.read;
        let cigar = r
            .cigar
            .iter()
            .map(|e| format!("{}{}", e.length, e.operator as char))
            .collect::<String>();
        Failure(2,format!("Read {} {}:{}-{} is malformed: read {edge} with deletion. Cigar: {cigar}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.",r.name,r.contig,r.start,r.end))
    }
    pub fn stepForwardOnGenome(&mut self) -> HtsResult<Option<u8>> {
        loop {
            let current = self.read.cigar.get(self.currentCigarElementOffset as usize);
            if current
                .is_none_or(|e| self.offsetIntoCurrentCigarElement.wrapping_add(1) >= e.length)
            {
                self.currentCigarElementOffset += 1;
                if (self.currentCigarElementOffset as usize) < self.read.cigar.len() {
                    self.offsetIntoCurrentCigarElement = -1;
                    continue;
                }
                if current.is_some_and(|e| e.operator == b'D') {
                    return Err(self.malformed("ends"));
                }
                self.offsetIntoCurrentCigarElement = 0;
                self.readOffset = self.read.bases.len() as i32;
                self.genomeOffset = self.genomeOffset.wrapping_add(1);
                return Ok(None);
            }
            let element = current.expect("positioned cursor");
            self.offsetIntoCurrentCigarElement += 1;
            match element.operator{
        b'H'|b'P'=>{self.offsetIntoCurrentCigarElement=element.length;continue;}
        b'S'|b'I'=>{self.offsetIntoCurrentCigarElement=element.length;self.readOffset=self.readOffset.wrapping_add(element.length);continue;}
        b'D' if self.readOffset<0=>return Err(self.malformed("starts")),
        b'N'|b'D'=>(),
        b'M'|b'='|b'X'=>self.readOffset=self.readOffset.wrapping_add(1),
        op=>return Err(Failure(3,format!("java.lang.IllegalStateException: Case statement didn't deal with cigar op: {}",op as char))),
     }
            self.genomeOffset = self.genomeOffset.wrapping_add(1);
            return Ok(Some(element.operator));
        }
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
        let element = &self.read.cigar[self.currentCigarElementOffset as usize];
        PileupElement::new(
            self.read.as_ref(),
            self.readOffset,
            element,
            self.currentCigarElementOffset,
            self.offsetIntoCurrentCigarElement,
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
