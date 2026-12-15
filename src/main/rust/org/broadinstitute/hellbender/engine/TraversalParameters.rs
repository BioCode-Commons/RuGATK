//! Read traversal over a list of mapped intervals and optionally unplaced reads.
#![allow(non_snake_case)]
use crate::simple_interval::SimpleInterval;

pub struct TraversalParameters<'a> {
    intervalsForTraversal: &'a [SimpleInterval],
    traverseUnmapped: bool,
}
impl<'a> TraversalParameters<'a> {
    pub fn new(
        intervalsForTraversal: Option<&'a [SimpleInterval]>,
        traverseUnmapped: bool,
    ) -> Self {
        Self {
            intervalsForTraversal: intervalsForTraversal.unwrap_or_default(),
            traverseUnmapped,
        }
    }
    pub fn getIntervalsForTraversal(&self) -> &'a [SimpleInterval] {
        self.intervalsForTraversal
    }
    pub fn traverseUnmappedReads(&self) -> bool {
        self.traverseUnmapped
    }
}
