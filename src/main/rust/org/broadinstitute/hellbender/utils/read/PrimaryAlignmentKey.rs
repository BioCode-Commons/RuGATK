//! GATK 4.7.0.0 primary-alignment identity for one SAM record.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMRecordQueryNameComparator};
use rupicard_jdk::java::lang::object::JavaHash;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
#[repr(i32)]
enum PairStatus {
    Unpaired,
    First,
    Second,
}

/// Borrows the record name without retaining or copying the rest of the record.
/// The Java methods below preserve deferred null-name errors. Native Eq and Hash
/// are for valid SAM keys, where a read name is present.
#[derive(Debug, Eq, PartialEq, Hash)]
pub struct PrimaryAlignmentKey<'a> {
    pairStatus: PairStatus,
    readName: Option<&'a str>,
}

impl<'a> PrimaryAlignmentKey<'a> {
    pub fn new(rec: &'a SAMRecord) -> HtsResult<Self> {
        let pairStatus = if !rec.getReadPairedFlag() {
            PairStatus::Unpaired
        } else if rec.getSecondOfPairFlag()
            .map_err(|error| Failure(3, format!("{}: {error}", error.className())))?
        {
            PairStatus::Second
        } else {
            PairStatus::First
        };
        Ok(Self { pairStatus, readName: rec.getReadName() })
    }

    /// Enum.hashCode uses object identity. Supply the three identities of the
    /// source process in declaration order (UNPAIRED, FIRST, SECOND).
    pub fn hashCode(&self, pairStatusHashes: &[i32; 3]) -> HtsResult<i32> {
        let name = self.readName.ok_or_else(|| Failure(3,
            r#"java.lang.NullPointerException: Cannot invoke "String.hashCode()" because "this.readName" is null"#.into(),
        ))?;
        Ok(name.java_hash().wrapping_mul(31)
            .wrapping_add(pairStatusHashes[self.pairStatus as usize]))
    }

    pub fn equals(&self, that: &Self) -> HtsResult<bool> {
        Ok(std::ptr::eq(self, that) || self.compareTo(that)? == 0)
    }

    pub fn compareTo(&self, that: &Self) -> HtsResult<i32> {
        let left = self.readName.ok_or_else(|| Failure(3,
            r#"java.lang.NullPointerException: Cannot invoke "String.compareTo(String)" because "this.readName" is null"#.into(),
        ))?;
        let right = that.readName.ok_or_else(|| Failure(3,
            r#"java.lang.NullPointerException: Cannot read field "value" because "anotherString" is null"#.into(),
        ))?;
        // Java returns the actual UTF-16 difference, including for name prefixes.
        let comp = SAMRecordQueryNameComparator::compareReadNames(left, right);
        if comp == 0 {
            Ok(self.pairStatus as i32 - that.pairStatus as i32)
        } else {
            Ok(comp)
        }
    }
}
