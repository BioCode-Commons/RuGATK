//! Read-only overlap index for sorted, disjoint high-coverage intervals.
//! In this case sorting by start also sorts by end.
#![allow(non_snake_case)]
use crate::sv_interval::SVInterval;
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
