//! Shared CIGAR cursor. The read and the active-state owner need not be
//! copied when a pileup element borrows the underlying read.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::CigarElement,
    failure::{Failure, HtsResult},
};

#[derive(Clone)]
pub(crate) struct Cursor {
    pub(crate) currentCigarElementOffset: i32,
    pub(crate) readOffset: i32,
    pub(crate) genomeOffset: i32,
    pub(crate) offsetIntoCurrentCigarElement: i32,
}
impl Cursor {
    pub(crate) fn new() -> Self {
        Self {
            currentCigarElementOffset: -1,
            readOffset: -1,
            genomeOffset: -1,
            offsetIntoCurrentCigarElement: -1,
        }
    }
    pub(crate) fn stepForwardOnGenome(
        &mut self,
        cigar: &[CigarElement],
        readLength: i32,
        malformed: impl Fn(&str) -> Failure,
    ) -> HtsResult<Option<u8>> {
        loop {
            let current = cigar.get(self.currentCigarElementOffset as usize);
            if current
                .is_none_or(|e| self.offsetIntoCurrentCigarElement.wrapping_add(1) >= e.length)
            {
                self.currentCigarElementOffset += 1;
                if (self.currentCigarElementOffset as usize) < cigar.len() {
                    self.offsetIntoCurrentCigarElement = -1;
                    continue;
                }
                if current.is_some_and(|e| e.operator == b'D') {
                    return Err(malformed("ends"));
                }
                self.offsetIntoCurrentCigarElement = 0;
                self.readOffset = readLength;
                self.genomeOffset = self.genomeOffset.wrapping_add(1);
                return Ok(None);
            }
            let element = current.expect("positioned cursor");
            self.offsetIntoCurrentCigarElement += 1;
            match element.operator{
        b'H'|b'P'=>{self.offsetIntoCurrentCigarElement=element.length;continue;}
        b'S'|b'I'=>{self.offsetIntoCurrentCigarElement=element.length;self.readOffset=self.readOffset.wrapping_add(element.length);continue;}
        b'D' if self.readOffset<0=>return Err(malformed("starts")),
        b'N'|b'D'=>(),
        b'M'|b'='|b'X'=>self.readOffset=self.readOffset.wrapping_add(1),
        op=>return Err(Failure(3,format!("java.lang.IllegalStateException: Case statement didn't deal with cigar op: {}",op as char))),
     }
            self.genomeOffset = self.genomeOffset.wrapping_add(1);
            return Ok(Some(element.operator));
        }
    }
}

pub(crate) fn malformed(
    name: &str,
    contig: &str,
    start: i32,
    end: i32,
    elements: &[CigarElement],
    edge: &str,
) -> Failure {
    let cigar = elements
        .iter()
        .map(|e| format!("{}{}", e.length, e.operator as char))
        .collect::<String>();
    Failure(2,format!("Read {name} {contig}:{start}-{end} is malformed: read {edge} with deletion. Cigar: {cigar}. Although the SAM spec technically permits such reads, this is often indicative of malformed files."))
}
