//! Reference snippets carry their current strand. A change of strand is
//! evaluated only when the transcript requests the opposite orientation.
use super::strand;
use std::borrow::Cow;
#[derive(Clone, PartialEq, Eq, Hash)]
pub(in crate::funcotate_segments) struct StrandCorrectedReferenceBases {
    strand: bool,
    strandCorrectedReferenceBases: String,
}
impl StrandCorrectedReferenceBases {
    pub(super) fn new(bases: &str, reverse: bool) -> Self {
        Self {
            strand: reverse,
            strandCorrectedReferenceBases: bases.to_owned(),
        }
    }
    pub(super) fn getStrand(&self) -> bool {
        self.strand
    }
    pub(super) fn getBaseString(&self, reverse: bool) -> Cow<'_, str> {
        strand::getBaseString(self.as_str(), self.getStrand() != reverse)
    }
    pub(in crate::funcotate_segments) fn as_str(&self) -> &str {
        &self.strandCorrectedReferenceBases
    }
}
