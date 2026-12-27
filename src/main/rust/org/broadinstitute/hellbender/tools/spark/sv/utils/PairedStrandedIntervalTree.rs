//! Nested interval index used for coherent-support queries.
#![allow(non_snake_case)]
use crate::{
    paired_stranded_intervals::PairedStrandedIntervals,
    stranded_interval::StrandedInterval,
    sv_interval::SVInterval,
};
use std::collections::BTreeMap;

type RightEnds<V> = BTreeMap<SVInterval, (bool, V)>;

pub struct PairedStrandedIntervalTree<V> {
    leftEnds: BTreeMap<SVInterval, (bool, RightEnds<V>)>,
}

impl<V> Default for PairedStrandedIntervalTree<V> {
    fn default() -> Self {
        Self { leftEnds: BTreeMap::new() }
    }
}

impl<V> PairedStrandedIntervalTree<V> {
    pub fn new() -> Self { Self::default() }
    pub fn size(&self) -> usize {
        self.leftEnds.values().map(|(_, right)| right.len()).sum()
    }
    pub fn contains(&self, pair: PairedStrandedIntervals) -> bool {
        let (left, right) = (pair.getLeft(), pair.getRight());
        let Some((strand, targets)) = self.leftEnds.get(&left.getInterval()) else {
            return false;
        };
        *strand == left.getStrand() && targets.get(&right.getInterval())
            .is_some_and(|(s, _)| *s == right.getStrand())
    }
    pub fn put(&mut self, pair: PairedStrandedIntervals, value: V) -> bool {
        if self.contains(pair) {
            return false;
        }
        let (left, right) = (pair.getLeft(), pair.getRight());
        // The left strand stays with the first insertion at a coordinate.
        // An existing right coordinate gets the new strand and value.
        let (_, targets) = self.leftEnds.entry(left.getInterval())
            .or_insert_with(|| (left.getStrand(), BTreeMap::new()));
        targets.insert(right.getInterval(), (right.getStrand(), value));
        true
    }
    pub fn remove(&mut self, pair: PairedStrandedIntervals) -> Option<V> {
        if !self.contains(pair) {
            return None;
        }
        let left = pair.getLeft().getInterval();
        let (_, targets) = self.leftEnds.get_mut(&left)?;
        let (_, value) = targets.remove(&pair.getRight().getInterval())?;
        if targets.is_empty() {
            self.leftEnds.remove(&left);
        }
        Some(value)
    }
    pub fn intoValues(self) -> impl Iterator<Item = V> {
        self.leftEnds.into_values().flat_map(|(_, targets)| {
            targets.into_values().map(|(_, v)| v)
        })
    }
    pub fn iterator(&self) -> impl Iterator<Item = (PairedStrandedIntervals, &V)> {
        self.leftEnds.iter().flat_map(|(&loc, (strand, targets))| {
            let left = StrandedInterval::new(loc, *strand);
            targets.iter().map(move |(&span, (s, value))| {
                (PairedStrandedIntervals::new(left, StrandedInterval::new(span, *s)), value)
            })
        })
    }
    pub fn overlappers(&self, query: PairedStrandedIntervals)
        -> impl Iterator<Item = (PairedStrandedIntervals, &V)>
    {
        let (left, right) = (query.getLeft(), query.getRight());
        let q = left.getInterval();
        let first = SVInterval { contig: q.contig, start: 0, end: 0 };
        self.leftEnds.range(first..)
            .take_while(move |(i, _)| i.contig == q.contig && i.start < q.end)
            .filter_map(move |(&loc, (strand, targets))| {
                if *strand != left.getStrand() || !loc.overlaps(q) {
                    return None;
                }
                // advance() starts a fresh left overlap for each next value.
                // Consequently only the first matching right end is emitted
                // per matching left coordinate, even when several overlap.
                let (&span, (s, value)) = targets.iter().find(|(interval, (s,_))| {
                    *s == right.getStrand() && interval.overlaps(right.getInterval())
                })?;
                Some((PairedStrandedIntervals::new(
                    StrandedInterval::new(loc, *strand),
                    StrandedInterval::new(span, *s),
                ), value))
            })
    }
}
