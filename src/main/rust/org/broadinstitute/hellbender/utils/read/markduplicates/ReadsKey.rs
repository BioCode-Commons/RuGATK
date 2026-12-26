//! Packed fragment key used by the Spark duplicate grouping step.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    mark_duplicates_spark_utils::{getLibraryForRead, UNKNOWN_LIBRARY},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct KeyForFragment(i64);

impl KeyForFragment {
    /// Java Objects.hash(keyValue) is Arrays.hashCode on one boxed Long.
    pub fn hashCode(&self) -> i32 {
        let longHash = (self.0 ^ (self.0 >> 32)) as i32;
        31i32.wrapping_add(longHash)
    }
}

impl std::fmt::Display for KeyForFragment {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

pub(crate) fn hashKeyForPassthroughRead(name: &str) -> KeyForFragment {
    use rupicard_jdk::java::lang::j_str::JStr;
    KeyForFragment(i64::from(JStr::from(name).hashCode()))
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub(crate) struct KeyForPair(KeyForFragment, i64);

#[derive(Clone, Copy)]
pub(crate) struct ReadEnd {
    pub(crate) index: i32,
    pub(crate) start: i32,
    pub(crate) reverse: bool,
    pub(crate) library: i8,
}
impl ReadEnd {
    pub(crate) fn fromMapped(
        read: &SAMRecord,
        header: &SAMFileHeader,
        libraries: &HashMap<&str, i8>,
    ) -> HtsResult<Self> {
        let reverse = read.getReadNegativeStrandFlag();
        let start = if reverse {
            read.getUnclippedEnd()
        } else {
            read.getUnclippedStart()
        }
        .map_err(user)?;
        let library = getLibraryForRead(read, header, UNKNOWN_LIBRARY)?;
        Ok(Self {
            index: header.getSequenceIndex(read.getReferenceName()),
            start,
            reverse,
            library: *libraries.get(library).ok_or("Missing library index")?,
        })
    }
    pub(crate) fn key(self) -> KeyForFragment {
        getKeyForFragment(self.start, self.reverse, self.index, self.library)
    }
}
pub(crate) fn getKeyForPair(first: ReadEnd, second: ReadEnd) -> KeyForPair {
    KeyForPair(
        first.key(),
        longKeyForFragment(second.start, second.reverse, second.index, 0),
    )
}

fn longKeyForFragment(start: i32, reverseStrand: bool, referenceIndex: i32, library: i8) -> i64 {
    // Java evaluates both masks as signed ints before widening to long.
    // In particular a negative masked reference can overwrite the start.
    (i64::from(start) << 32)
        | i64::from((referenceIndex << 16) & -65536)
        | i64::from((i32::from(library) << 8) & 0x0000ff00)
        | i64::from(reverseStrand)
}

pub(crate) fn getKeyForFragment(
    start: i32,
    reverseStrand: bool,
    referenceIndex: i32,
    library: i8,
) -> KeyForFragment {
    KeyForFragment(longKeyForFragment(
        start,
        reverseStrand,
        referenceIndex,
        library,
    ))
}
