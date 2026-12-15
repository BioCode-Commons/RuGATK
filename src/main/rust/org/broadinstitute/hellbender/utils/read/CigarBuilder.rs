//! GATK CIGAR builder. Keep terminal deletions for Haplotype.setCigar.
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
    keep_terminal_deletions: bool,
    leadingDeletionBasesRemoved: i32,
    trailingDeletionBasesRemoved: i32,
}
impl CigarBuilder {
    pub fn new(removeDeletionsAtEnds: bool) -> Self {
        Self {
            keep_terminal_deletions: !removeDeletionsAtEnds,
            ..Self::default()
        }
    }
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
        if !self.keep_terminal_deletions
            && op == b'D'
            && (matches!(last, None | Some(b'H' | b'S'))
                || (last == Some(b'I')
                    && (n == 1 || matches!(self.elements[n - 2].operator, b'H' | b'S'))))
        {
            self.leadingDeletionBasesRemoved = self
                .leadingDeletionBasesRemoved
                .wrapping_add(element.length);
            return Ok(());
        }
        self.advanceSectionAndValidateCigarOrder(op)?;
        if last == Some(op) {
            self.elements[n - 1].length += element.length;
        } else if matches!(op, b'H' | b'S') {
            if !self.keep_terminal_deletions
                && self
                    .elements
                    .last()
                    .is_some_and(|e| !e.consumes_read_bases && !matches!(e.operator, b'H' | b'S'))
            {
                self.trailingDeletionBasesRemoved = self
                    .trailingDeletionBasesRemoved
                    .wrapping_add(self.elements.pop().expect("terminal element").length);
            } else if !self.keep_terminal_deletions
                && self.lastTwoElementsWereDeletionAndInsertion()
            {
                self.trailingDeletionBasesRemoved = self
                    .trailingDeletionBasesRemoved
                    .wrapping_add(self.elements.remove(n - 2).length);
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
    pub fn make(self) -> HtsResult<Vec<CigarElement>> {
        Ok(self.makeAndRecordDeletionsRemovedResult()?.cigar)
    }

    pub fn makeAndRecordDeletionsRemovedResult(mut self) -> HtsResult<CigarBuilderResult> {
        if self.section == Section::LeftSoft
            && self.elements.first().is_some_and(|e| e.operator == b'S')
        {
            return Err(Failure(3, "cigar is completely soft-clipped".into()));
        }
        if !self.keep_terminal_deletions && self.elements.last().is_some_and(|e| e.operator == b'D')
        {
            self.trailingDeletionBasesRemoved = self
                .trailingDeletionBasesRemoved
                .wrapping_add(self.elements.pop().expect("terminal element").length);
        } else if !self.keep_terminal_deletions && self.lastTwoElementsWereDeletionAndInsertion() {
            self.trailingDeletionBasesRemoved = self
                .trailingDeletionBasesRemoved
                .wrapping_add(self.elements.remove(self.elements.len() - 2).length);
        }
        if self.elements.is_empty() {
            return Err(Failure(
                3,
                "No cigar elements left after removing leading and trailing deletions.".into(),
            ));
        }
        Ok(CigarBuilderResult {
            cigar: self.elements,
            leading: self.leadingDeletionBasesRemoved,
            trailing: self.trailingDeletionBasesRemoved,
        })
    }
}

/// The normalized cigar and the reference bases lost at each end.
#[derive(Debug)]
pub struct CigarBuilderResult {
    pub(crate) cigar: Vec<CigarElement>,
    pub(crate) leading: i32,
    pub(crate) trailing: i32,
}

impl CigarBuilderResult {
    pub fn getCigar(&self) -> &[CigarElement] {
        &self.cigar
    }
    pub fn getLeadingDeletionBasesRemoved(&self) -> i32 {
        self.leading
    }
    pub fn getTrailingDeletionBasesRemoved(&self) -> i32 {
        self.trailing
    }
}
