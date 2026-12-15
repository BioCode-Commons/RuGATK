//! GATK's default builder, which removes terminal deletions.
#![allow(non_snake_case)]
use crate::{
    cigar_utils::CigarElement,
    reference_types::{Failure, HtsResult},
};

#[derive(Default, PartialEq)]
enum Section {
    #[default]
    LeftHard,
    LeftSoft,
    Middle,
    RightSoft,
    RightHard,
}
#[derive(Default)]
pub(crate) struct CigarBuilder {
    elements: Vec<CigarElement>,
    section: Section,
}
impl CigarBuilder {
    fn advanceSectionAndValidateCigarOrder(&mut self, operator: u8) -> HtsResult<()> {
        use Section::*;
        self.section = match (&self.section, operator) {
            (LeftHard, b'H') => LeftHard,
            (_, b'H') => RightHard,
            (RightHard, b'S') => {
                return Err(Failure(
                    3,
                    "cigar has already reached its right hard clip".into(),
                ))
            }
            (LeftHard | LeftSoft, b'S') => LeftSoft,
            (_, b'S') => RightSoft,
            (RightHard | RightSoft, _) => {
                return Err(Failure(3, "cigar has already reached right clip".into()))
            }
            _ => Middle,
        };
        Ok(())
    }
    fn lastTwoElementsWereDeletionAndInsertion(&self) -> bool {
        matches!(
            self.elements.as_slice(),
            [
                ..,
                CigarElement { operator: b'D', .. },
                CigarElement { operator: b'I', .. }
            ]
        )
    }
    pub fn add(&mut self, element: CigarElement) -> HtsResult<()> {
        if element.length == 0 {
            return Ok(());
        }
        let op = element.operator;
        let n = self.elements.len();
        let last = self.elements.last().map(|el| el.operator);
        if op == b'D'
            && (matches!(last, None | Some(b'H' | b'S'))
                || (last == Some(b'I')
                    && (n == 1 || matches!(self.elements[n - 2].operator, b'H' | b'S'))))
        {
            return Ok(());
        }
        self.advanceSectionAndValidateCigarOrder(op)?;
        if last == Some(op) {
            self.elements[n - 1].length += element.length;
        } else if matches!(op, b'H' | b'S') {
            if self
                .elements
                .last()
                .is_some_and(|e| !e.consumes_read_bases && !matches!(e.operator, b'H' | b'S'))
            {
                self.elements.pop();
            } else if self.lastTwoElementsWereDeletionAndInsertion() {
                self.elements.remove(n - 2);
            }
            self.elements.push(element);
        } else if op == b'D' && last == Some(b'I') {
            if self.lastTwoElementsWereDeletionAndInsertion() {
                self.elements[n - 2].length += element.length;
            } else {
                self.elements.insert(n - 1, element);
            }
        } else {
            self.elements.push(element);
        }
        Ok(())
    }
    pub fn make(mut self) -> HtsResult<Vec<CigarElement>> {
        if self.section == Section::LeftSoft
            && self.elements.first().is_some_and(|e| e.operator == b'S')
        {
            return Err(Failure(3, "cigar is completely soft-clipped".into()));
        }
        if self.elements.last().is_some_and(|e| e.operator == b'D') {
            self.elements.pop();
        } else if self.lastTwoElementsWereDeletionAndInsertion() {
            self.elements.remove(self.elements.len() - 2);
        }
        if self.elements.is_empty() {
            return Err(Failure(
                3,
                "No cigar elements left after removing leading and trailing deletions.".into(),
            ));
        }
        Ok(self.elements)
    }
}
