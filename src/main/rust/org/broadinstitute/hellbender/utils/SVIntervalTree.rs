//! Read-only overlap index for sorted, disjoint high-coverage intervals.
//! In this case sorting by start also sorts by end.
#![allow(non_snake_case)]
use crate::sv_interval::SVInterval;
#[derive(Clone)]
pub(crate) struct SVIntervalTree(Vec<SVInterval>);
impl SVIntervalTree {
    pub(crate) fn fromDisjoint(regions: Vec<SVInterval>) -> Self {
        debug_assert!(regions.windows(2).all(|w| w[0].isUpstreamOf(w[1])));
        Self(regions)
    }
    pub(crate) fn overlappers(
        &self,
        interval: SVInterval,
    ) -> impl Iterator<Item = SVInterval> + '_ {
        let first = self.0.partition_point(|&v| v.isUpstreamOf(interval));
        self.0[first..]
            .iter()
            .copied()
            .take_while(move |&v| v.overlaps(interval))
    }
}

/// Index of overlapping, labeled intervals. The ordered construction stage
/// replaces duplicate keys (SVIntervalTree.put). Prefix maxima let a query
/// include long intervals starting well before the search window.
pub struct LabeledSVIntervalTree<T> {
    entries: Vec<(SVInterval, T)>,
    maximum_end: Vec<(i32, i32)>,
}
impl<T> LabeledSVIntervalTree<T> {
    pub(crate) fn new(values: std::collections::BTreeMap<SVInterval, T>) -> Self {
        let entries: Vec<_> = values.into_iter().collect();
        let mut maximum_end = Vec::with_capacity(entries.len());
        let mut maximum = (i32::MIN, i32::MIN);
        for (interval, _) in &entries {
            maximum = maximum.max((interval.contig, interval.end));
            maximum_end.push(maximum);
        }
        Self {
            entries,
            maximum_end,
        }
    }
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &(SVInterval, T)> {
        self.entries.iter()
    }
    pub fn size(&self) -> usize { self.entries.len() }
    pub fn overlapFraction<U>(&self, that: &LabeledSVIntervalTree<U>) -> f32 {
        let count = self.entries.iter()
            .filter(|(q,_)| that.overlappers(*q).next().is_some())
            .count();
        count as f32 / self.size() as f32
    }
    pub fn overlappers(&self, q: SVInterval) -> impl Iterator<Item = &(SVInterval, T)> {
        let first = self
            .maximum_end
            .partition_point(|&bound| bound <= (q.contig, q.start));
        self.entries[first..]
            .iter()
            .take_while(move |(i, _)| (i.contig, i.start) < (q.contig, q.end))
            .filter(move |(i, _)| i.overlaps(q))
    }
    pub(crate) fn findByIndex(&self, idx: usize) -> Option<&(SVInterval, T)> {
        self.entries.get(idx)
    }
    pub(crate) fn min(&self, q: SVInterval) -> Option<&(SVInterval, T)> {
        self.entries
            .get(self.entries.partition_point(|(i, _)| *i < q))
    }
    pub(crate) fn max(&self, q: SVInterval) -> Option<&(SVInterval, T)> {
        let next = self.entries.partition_point(|(i, _)| *i <= q);
        self.entries.get(next.checked_sub(1)?)
    }
}
