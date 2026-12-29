//! Sequence data shared by the assembly graph vertex types.
use crate::kmer::byteHash;
use std::{fmt, rc::Rc};
#[derive(Clone)]
pub struct BaseVertex {
    sequence: Rc<[u8]>,
    additionalInfo: String,
    cachedHashCode: i32,
}
impl BaseVertex {
    pub fn new(sequence: Rc<[u8]>) -> Self {
        let cachedHashCode = byteHash(&sequence, 1);
        Self {
            sequence,
            additionalInfo: String::new(),
            cachedHashCode,
        }
    }
    pub fn length(&self) -> i32 {
        self.sequence.len() as i32
    }
    pub fn isEmpty(&self) -> bool {
        self.sequence.is_empty()
    }
    pub fn seqEquals(&self, b: &Self) -> bool {
        self.sequence == b.sequence
    }
    pub fn hashCode(&self) -> i32 {
        self.cachedHashCode
    }
    pub fn getSequence(&self) -> &[u8] {
        &self.sequence
    }
    pub fn getSequenceString(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }
    pub fn getAdditionalSequence(&self, _source: bool) -> &[u8] {
        self.getSequence()
    }
    pub fn setAdditionalInfo(&mut self, info: String) {
        self.additionalInfo = info
    }
    pub fn getAdditionalInfo(&self) -> &str {
        &self.additionalInfo
    }
    pub fn hasAmbiguousSequence(&self) -> bool {
        self.sequence
            .iter()
            .any(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'T' | b'G' | b'C'))
    }
}
impl PartialEq for BaseVertex {
    fn eq(&self, b: &Self) -> bool {
        self.cachedHashCode == b.cachedHashCode && self.seqEquals(b)
    }
}
impl Eq for BaseVertex {}
impl fmt::Display for BaseVertex {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.getSequenceString())
    }
}

#[path = "BaseVertex/identity.rs"]
mod identity;
pub use identity::GraphContext;
pub(crate) use identity::{GraphObjects, Identity};
