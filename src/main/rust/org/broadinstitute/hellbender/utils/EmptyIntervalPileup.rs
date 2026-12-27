//! EmptyIntervalPileup has a reference and no rows. Row-based access
//! throws even for insertAt, unlike a nonempty pileup's absent insertion.
use super::{Failure, ReferenceBases, SAMRecord};
pub struct EmptyIntervalPileup<'a> {
    referenceBases: ReferenceBases<'a>,
}
impl<'a> EmptyIntervalPileup<'a> {
    pub(super) fn new(referenceBases: ReferenceBases<'a>) -> Self {
        Self { referenceBases }
    }
    pub fn reference(&self) -> &ReferenceBases<'a> {
        &self.referenceBases
    }
    pub fn reads(&self) -> &[SAMRecord] {
        &[]
    }
    pub fn width(&self) -> i32 {
        self.referenceBases.getInterval().size()
    }
    pub fn height(&self) -> i32 {
        0
    }
    pub(super) fn outOfBounds(&self) -> Failure {
        Failure(3, "java.lang.IndexOutOfBoundsException".into())
    }
}
