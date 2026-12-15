//! Allelic depths accumulated by the reference-confidence model.
#![allow(non_snake_case)]
#[derive(Default)]
pub struct ReferenceConfidenceResult {
    pub refDepth: i32,
    pub nonRefDepth: i32,
}
impl ReferenceConfidenceResult {
    pub fn getDP(&self) -> i32 {
        self.refDepth.wrapping_add(self.nonRefDepth)
    }
    pub fn getAD(&self) -> [i32; 2] {
        [self.refDepth, self.nonRefDepth]
    }
}
