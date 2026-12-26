//! An ordered pair of GATKPath values and the results of their sequence comparison.
#![allow(non_snake_case)]
use crate::reference_sequence_table::{Reference, ReferenceSequenceTable};
#[cfg(feature = "htsjdk-jni")]
use crate::reference_types::HtsResult;
#[cfg(feature = "htsjdk-jni")]
use jni::JNIEnv;
use std::collections::BTreeSet;
use std::fmt::Write;

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Status {
    EXACT_MATCH,
    DIFFER_IN_SEQUENCE_NAMES,
    DIFFER_IN_SEQUENCE,
    DIFFER_IN_SEQUENCES_PRESENT,
    SUPERSET,
    SUBSET,
}

pub struct ReferencePair {
    ref1: Reference,
    ref2: Reference,
    ref1ColumnIndex: usize,
    ref2ColumnIndex: usize,
    analysis: BTreeSet<Status>,
}

impl ReferencePair {
    pub fn new(table: &ReferenceSequenceTable, ref1: &Reference, ref2: &Reference) -> Self {
        Self {
            ref1: ref1.clone(),
            ref2: ref2.clone(),
            ref1ColumnIndex: table.getColumnIndices()[&ref1.name],
            ref2ColumnIndex: table.getColumnIndices()[&ref2.name],
            analysis: BTreeSet::from([Status::EXACT_MATCH]),
        }
    }
    pub fn getRef1(&self) -> &Reference {
        &self.ref1
    }
    pub fn getRef2(&self) -> &Reference {
        &self.ref2
    }
    pub fn getRef1AsString(&self) -> &str {
        &self.ref1.name
    }
    pub fn getRef2AsString(&self) -> &str {
        &self.ref2.name
    }
    pub fn getRef1ColumnIndex(&self) -> usize {
        self.ref1ColumnIndex
    }
    pub fn getRef2ColumnIndex(&self) -> usize {
        self.ref2ColumnIndex
    }
    pub fn getAnalysis(&self) -> &BTreeSet<Status> {
        &self.analysis
    }
    pub fn addStatus(&mut self, status: Status) {
        self.analysis.insert(status);
    }
    pub fn removeStatus(&mut self, status: Status) {
        self.analysis.remove(&status);
    }
    pub fn statusAsString(&self) -> String {
        let mut text = String::new();
        for status in self.getAnalysis() {
            writeln!(text, "\t{status:?}").expect("writing to String");
        }
        text
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn equals(&self, env: &mut JNIEnv, other: &Self) -> HtsResult<bool> {
        Ok(self.ref1.equals(env, &other.ref1)? && self.ref2.equals(env, &other.ref2)?)
    }
    #[cfg(feature = "htsjdk-jni")]
    pub fn hashCode(&self, env: &mut JNIEnv) -> HtsResult<i32> {
        let hash = 31_i32.wrapping_add(self.ref1.hashCode(env)?);
        Ok(hash.wrapping_mul(31).wrapping_add(self.ref2.hashCode(env)?))
    }
}

impl std::fmt::Display for ReferencePair {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "REFERENCE PAIR: {}, {}\nStatus:\n{}",
            self.getRef1AsString(),
            self.getRef2AsString(),
            self.statusAsString()
        )
    }
}
