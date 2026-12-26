//! One period and repeat-count bin. The final repeat bin includes longer loci.
#![allow(non_snake_case)]
use crate::{dragstr_locus_case::DragstrLocusCase, failure::HtsResult};
pub(crate) struct DragstrLocusCases {
    pub(crate) period: usize,
    pub(crate) repeatLength: usize,
    pub(crate) cases: Vec<DragstrLocusCase>,
}
impl DragstrLocusCases {
    pub(crate) fn new(period: usize, repeatLength: usize) -> Self {
        Self {
            period,
            repeatLength,
            cases: Vec::new(),
        }
    }
    pub(crate) fn add(&mut self, case: DragstrLocusCase) -> HtsResult<()> {
        if case.locus.period as usize != self.period || case.locus.getRepeats() < self.repeatLength
        {
            return Err("Invalid period or repeat count".into());
        }
        self.cases.push(case);
        Ok(())
    }
    pub(crate) fn qualifyingOnly(&self, minDepth: i32, minMQ: i32, maxSup: i32) -> Self {
        let mut result = Self::new(self.period, self.repeatLength);
        result.cases.extend(
            self.cases
                .iter()
                .copied()
                .filter(|c| c.qualifies(minDepth, minMQ, maxSup)),
        );
        result
    }
}
