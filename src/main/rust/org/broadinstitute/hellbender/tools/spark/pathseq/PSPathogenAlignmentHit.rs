//! Taxonomic hits of a single read template. Duplicate IDs are retained here.
#![allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct PSPathogenAlignmentHit {
    pub taxIDs: Vec<i32>,
    pub numMates: i32,
}
impl PSPathogenAlignmentHit {
    pub fn new(taxIDs: impl IntoIterator<Item = i32>, numMates: i32) -> Self {
        Self { taxIDs: taxIDs.into_iter().collect(), numMates }
    }
}
