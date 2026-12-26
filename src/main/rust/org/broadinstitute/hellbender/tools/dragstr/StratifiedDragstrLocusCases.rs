//! Stratification and ordered concatenation of per-shard locus statistics.
#![allow(non_snake_case)]
use crate::{
    dragstr_locus_case::DragstrLocusCase, dragstr_locus_cases::DragstrLocusCases,
    failure::HtsResult, queryname_sam::exception,
};
pub(crate) struct StratifiedDragstrLocusCases {
    pub(crate) perPeriodAndRepeat: Vec<Vec<DragstrLocusCases>>,
}
impl StratifiedDragstrLocusCases {
    pub(crate) fn make(periods: usize, repeats: usize) -> Self {
        Self {
            perPeriodAndRepeat: (1..=periods)
                .map(|p| {
                    (1..=repeats)
                        .map(|n| DragstrLocusCases::new(p, n))
                        .collect()
                })
                .collect(),
        }
    }
    pub(crate) fn add(&mut self, c: DragstrLocusCase) -> HtsResult<()> {
        let idx = c.locus.period as usize - 1;
        let n = self.perPeriodAndRepeat.len();
        let row = self.perPeriodAndRepeat.get_mut(idx).ok_or_else(|| {
            exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {idx} out of bounds for length {n}"),
            )
        })?;
        let repeat = c.locus.getRepeats().min(row.len());
        if repeat == 0 {
            return Err(exception(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index -1 out of bounds for length {}", row.len()),
            ));
        }
        row[repeat - 1].add(c)
    }
    pub(crate) fn get(&self, p: usize, r: usize) -> &DragstrLocusCases {
        let row = &self.perPeriodAndRepeat[p - 1];
        &row[r.min(row.len()) - 1]
    }
    pub(crate) fn addAll(&mut self, other: Self) {
        for (a, b) in self
            .perPeriodAndRepeat
            .iter_mut()
            .flatten()
            .zip(other.perPeriodAndRepeat.into_iter().flatten())
        {
            a.cases.extend(b.cases);
        }
    }
    pub(crate) fn qualifyingOnly(&self, minDepth: i32, minMQ: i32, maxSup: i32) -> Self {
        Self {
            perPeriodAndRepeat: self
                .perPeriodAndRepeat
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|cases| cases.qualifyingOnly(minDepth, minMQ, maxSup))
                        .collect()
                })
                .collect(),
        }
    }
}
