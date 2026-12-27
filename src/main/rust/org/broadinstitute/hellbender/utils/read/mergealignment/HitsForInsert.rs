//! All primary, secondary and supplementary alignments for one template.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{failure::HtsResult, queryname_sam::exception};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTag, SAMTagValue};

#[derive(Debug, Copy, Clone, Eq, PartialEq)]
pub enum NumPrimaryAlignmentState {
    NONE,
    ONE,
    MORE_THAN_ONE,
}

#[derive(Default)]
pub struct HitsForInsert {
    pub(crate) firstOfPairOrFragment: Vec<Option<SAMRecord>>,
    pub(crate) secondOfPair: Vec<Option<SAMRecord>>,
    supplementalFirstOfPairOrFragment: Vec<SAMRecord>,
    supplementalSecondOfPair: Vec<SAMRecord>,
}

impl HitsForInsert {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn getReadName(&self) -> HtsResult<Option<&str>> {
        Ok(self.getRepresentativeRead()?.getReadName())
    }
    pub fn isPaired(&self) -> HtsResult<bool> {
        Ok(self.getRepresentativeRead()?.getReadPairedFlag())
    }
    pub fn getRepresentativeRead(&self) -> HtsResult<&SAMRecord> {
        self.firstOfPairOrFragment
            .iter()
            .chain(&self.secondOfPair)
            .flatten()
            .next()
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalStateException",
                    "Should not be called if numHits == 0",
                )
            })
    }
    pub fn numHits(&self) -> usize {
        self.firstOfPairOrFragment
            .len()
            .max(self.secondOfPair.len())
    }
    pub fn hasSupplementalHits(&self) -> bool {
        !self.supplementalFirstOfPairOrFragment.is_empty()
            || !self.supplementalSecondOfPair.is_empty()
    }
    pub fn getFirstOfPair(&self, i: usize) -> Option<&SAMRecord> {
        self.firstOfPairOrFragment.get(i)?.as_ref()
    }
    pub fn getSecondOfPair(&self, i: usize) -> Option<&SAMRecord> {
        self.secondOfPair.get(i)?.as_ref()
    }
    pub fn addFirstOfPairOrFragment(&mut self, rec: SAMRecord) {
        self.firstOfPairOrFragment.push(Some(rec))
    }
    pub fn addSecondOfPair(&mut self, rec: SAMRecord) {
        self.secondOfPair.push(Some(rec))
    }
    pub fn addSupplementalFirstOfPairOrFragment(&mut self, rec: SAMRecord) {
        self.supplementalFirstOfPairOrFragment.push(rec)
    }
    pub fn addSupplementalSecondOfPair(&mut self, rec: SAMRecord) {
        self.supplementalSecondOfPair.push(rec)
    }
    pub fn getSupplementalFirstOfPairOrFragment(&self) -> &[SAMRecord] {
        &self.supplementalFirstOfPairOrFragment
    }
    pub fn getSupplementalSecondOfPair(&self) -> &[SAMRecord] {
        &self.supplementalSecondOfPair
    }
    pub fn getFragment(&self, i: usize) -> HtsResult<&SAMRecord> {
        let rec=self.firstOfPairOrFragment.get(i).ok_or_else(||exception("java.lang.IndexOutOfBoundsException",format!("Index {i} out of bounds for length {}",self.firstOfPairOrFragment.len())))?
   .as_ref().ok_or_else(||exception("java.lang.NullPointerException","Cannot invoke \"htsjdk.samtools.SAMRecord.getReadPairedFlag()\" because \"samRecord\" is null"))?;
        if rec.getReadPairedFlag() {
            return Err(exception(
                "java.lang.UnsupportedOperationException",
                "getFragment called for paired read",
            ));
        }
        Ok(rec)
    }
    pub fn setPrimaryAlignment(&mut self, primaryAlignmentIndex: i32) -> HtsResult<()> {
        if primaryAlignmentIndex < 0 || primaryAlignmentIndex as usize >= self.numHits() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "primaryAlignmentIndex({primaryAlignmentIndex}) out of range for numHits({})",
                    self.numHits()
                ),
            ));
        }
        for list in [&mut self.firstOfPairOrFragment, &mut self.secondOfPair] {
            for (i, rec) in list.iter_mut().enumerate() {
                if let Some(rec) = rec {
                    rec.setSecondaryAlignment(i != primaryAlignmentIndex as usize)
                }
            }
        }
        Ok(())
    }
    pub(crate) fn setHitIndex(rec: &mut SAMRecord, index: Option<usize>) -> HtsResult<()> {
        rec.setAttribute(SAMTag::HI, index.map(|i| SAMTagValue::Integer(i as i32)))
            .map_err(|e| exception(e.className(), e))
    }
    pub fn coordinateByHitIndex(&mut self) -> HtsResult<()> {
        // Sort indices instead of moving whole SAM records in each comparison.
        // The last key follows all i32 keys and preserves untagged input order.
        fn ordered(list: &[Option<SAMRecord>]) -> HtsResult<Vec<(Option<i32>, usize)>> {
            let mut order = Vec::with_capacity(list.len());
            for (i, r) in list.iter().enumerate() {
                let r = r.as_ref().ok_or_else(|| {
                    exception(
                        "java.lang.NullPointerException",
                        "Missing record while ordering by HI",
                    )
                })?;
                let key = r
                    .getIntegerAttribute(SAMTag::HI)
                    .map_err(|e| exception(e.className(), e))?;
                order.push((key, i));
            }
            order.sort_by_key(|&(key, _)| key.map_or(i64::MAX, i64::from));
            Ok(order)
        }
        let mut a = ordered(&self.firstOfPairOrFragment)?.into_iter().peekable();
        let mut b = ordered(&self.secondOfPair)?.into_iter().peekable();
        let mut left = Vec::with_capacity(a.len());
        let mut right = Vec::with_capacity(b.len());
        while let (Some(&(l, li)), Some(&(r, ri))) = (a.peek(), b.peek()) {
            // The original pairs a tagged left with an untagged right, but shifts
            // an untagged left past all tagged rights. Preserve that asymmetry.
            let (use_left, use_right) = match (l, r) {
                (Some(x), Some(y)) => (x <= y, y <= x),
                (None, Some(_)) => (false, true),
                (None, None) => (true, false),
                (Some(_), None) => (true, true),
            };
            left.push(if use_left {
                a.next();
                self.firstOfPairOrFragment[li].take()
            } else {
                None
            });
            right.push(if use_right {
                b.next();
                self.secondOfPair[ri].take()
            } else {
                None
            });
        }
        left.extend(a.map(|(_, i)| self.firstOfPairOrFragment[i].take()));
        right.extend(b.map(|(_, i)| self.secondOfPair[i].take()));
        self.firstOfPairOrFragment = left;
        self.secondOfPair = right;
        // Use the aligned slot, including gaps, as the new HI value.
        for i in 0..self.numHits() {
            let l = self
                .firstOfPairOrFragment
                .get_mut(i)
                .and_then(Option::as_mut);
            let r = self.secondOfPair.get_mut(i).and_then(Option::as_mut);
            let value = (l.is_some() && r.is_some()).then_some(i);
            if let Some(x) = l {
                Self::setHitIndex(x, value)?;
            }
            if let Some(x) = r {
                Self::setHitIndex(x, value)?;
            }
        }
        Ok(())
    }
    pub fn tallyPrimaryAlignments(&self, firstEnd: bool) -> NumPrimaryAlignmentState {
        let list = if firstEnd {
            &self.firstOfPairOrFragment
        } else {
            &self.secondOfPair
        };
        match list
            .iter()
            .flatten()
            .filter(|r| !r.isSecondaryOrSupplementary())
            .take(2)
            .count()
        {
            0 => NumPrimaryAlignmentState::NONE,
            1 => NumPrimaryAlignmentState::ONE,
            _ => NumPrimaryAlignmentState::MORE_THAN_ONE,
        }
    }
    pub(crate) fn staggerSecondaryAlignments(&mut self) {
        let amount = self.firstOfPairOrFragment.len().saturating_sub(1);
        if amount != 0 && self.secondOfPair.len() > 1 {
            self.secondOfPair
                .splice(1..1, std::iter::repeat_with(|| None).take(amount));
        }
    }
}
