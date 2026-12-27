//! The segment's coordinate fields are independent of the chosen
//! transcript. Keep 1-based closed bounds and the original contig spelling.
use super::AnnotatedInterval;

pub(super) const CONTIG_FIELD_NAME: &str = "CONTIG";
pub(super) const START_FIELD_NAME: &str = "START";
pub(super) const END_FIELD_NAME: &str = "END";
pub(super) struct LocatableFuncotation<'a> {
    pub contig: &'a str,
    pub start: String,
    pub end: String,
}

pub(super) fn create(locatable: &AnnotatedInterval) -> LocatableFuncotation<'_> {
    LocatableFuncotation {
        contig: locatable.getContig(),
        start: locatable.getStart().to_string(),
        end: locatable.getEnd().to_string(),
    }
}
