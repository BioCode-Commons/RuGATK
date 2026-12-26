//! GATK 4.7.0.0 ReadPair, grouped by exact read name.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::{exception, sam_error},
    read_walker_native::mapped,
};
use ruhtsjdk::htsjdk::samtools::SAMRecord;

pub struct ReadPair {
    pub(crate) firstOfPair: Option<SAMRecord>,
    pub(crate) secondOfPair: Option<SAMRecord>,
    secondaryAlignments: Vec<SAMRecord>,
    supplementaryAlignments: Vec<SAMRecord>,
    queryName: String,
}

impl ReadPair {
    pub fn new(read: SAMRecord) -> HtsResult<Self> {
        let mut pair = Self {
            firstOfPair: None,
            secondOfPair: None,
            secondaryAlignments: Vec::new(),
            supplementaryAlignments: Vec::new(),
            queryName: read.getReadName().unwrap_or("null").to_owned(),
        };
        pair.add(read)?;
        Ok(pair)
    }

    pub fn numberOfAlignments(&self) -> usize {
        self.firstOfPair.is_some() as usize
            + self.secondOfPair.is_some() as usize
            + self.secondaryAlignments.len()
            + self.supplementaryAlignments.len()
    }

    pub fn getName(&self) -> &str {
        &self.queryName
    }
    pub fn getFirstOfPair(&self) -> Option<&SAMRecord> {
        self.firstOfPair.as_ref()
    }
    pub fn getSecondOfPair(&self) -> Option<&SAMRecord> {
        self.secondOfPair.as_ref()
    }
    pub fn getSecondaryAlignments(&self) -> &[SAMRecord] {
        &self.secondaryAlignments
    }

    fn isPrimaryAlignment(read: &SAMRecord) -> bool {
        !read.isSecondaryOrSupplementary()
    }

    pub fn add(&mut self, read: SAMRecord) -> HtsResult<()> {
        let name = read.getReadName().unwrap_or("null");
        if name != self.queryName {
            return Err(Failure(
                2,
                format!("Read names do not match: {} vs {name}", self.queryName),
            ));
        }
        if Self::isPrimaryAlignment(&read)
            && read.getReadPairedFlag()
            && read.getFirstOfPairFlag().map_err(sam_error)?
        {
            if self.firstOfPair.is_some() {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    format!("The primary firstOfPair is already set. Read = {name}"),
                ));
            }
            self.firstOfPair = Some(read);
        } else if Self::isPrimaryAlignment(&read)
            && read.getReadPairedFlag()
            && read.getSecondOfPairFlag().map_err(sam_error)?
        {
            if self.secondOfPair.is_some() {
                return Err(exception(
                    "java.lang.IllegalStateException",
                    format!("The primary secondOfPair is already set. Read = {name}"),
                ));
            }
            self.secondOfPair = Some(read);
        } else if read.isSecondaryAlignment() {
            self.secondaryAlignments.push(read);
        } else if read.getSupplementaryAlignmentFlag() {
            self.supplementaryAlignments.push(read);
        } else {
            return Err(Failure(
                2,
                format!(
                    "Unknown read type: {}",
                    if mapped(&read) {
                        read.getReferenceName()
                    } else {
                        "null"
                    }
                ),
            ));
        }
        Ok(())
    }

    pub fn isDuplicateMarked(&self) -> HtsResult<bool> {
        let missing = |field: &str| {
            exception("java.lang.NullPointerException", format!(
            "Cannot invoke \"org.broadinstitute.hellbender.utils.read.GATKRead.isDuplicate()\" because \"this.{field}\" is null"))
        };
        let first = self
            .getFirstOfPair()
            .ok_or_else(|| missing("firstOfPair"))?;
        let second = self
            .getSecondOfPair()
            .ok_or_else(|| missing("secondOfPair"))?;
        let duplicate = first.getDuplicateReadFlag();
        if second.getDuplicateReadFlag() != duplicate
            || self
                .secondaryAlignments
                .iter()
                .any(|r| r.getDuplicateReadFlag() != duplicate)
        {
            return Err(Failure(
                2,
                if duplicate {
                    format!(
                        "First of pair a duplicate but the rest is not{}",
                        self.queryName
                    )
                } else {
                    format!(
                        "First of pair a not duplicate but the rest is {}",
                        self.queryName
                    )
                },
            ));
        }
        Ok(duplicate)
    }

    pub fn getReads(&self, onlyPrimaryAlignments: bool) -> HtsResult<[Option<&SAMRecord>; 2]> {
        // Arrays.asList is fixed-size: Java addAll throws on the first
        // nonempty list, and is a no-op for two empty lists.
        if !onlyPrimaryAlignments
            && (!self.secondaryAlignments.is_empty() || !self.supplementaryAlignments.is_empty())
        {
            return Err(Failure(
                3,
                format!(
                    "java.lang.UnsupportedOperationException\nRust source: {}:{}",
                    file!(),
                    line!()
                ),
            ));
        }
        Ok([self.getFirstOfPair(), self.getSecondOfPair()])
    }
}
