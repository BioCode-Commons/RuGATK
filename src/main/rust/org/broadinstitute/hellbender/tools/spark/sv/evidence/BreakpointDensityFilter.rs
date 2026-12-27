//! Sorted traversal of evidence groups, preserving insertion order within
//! a group. Mapping quality is applied when ReadClassifier builds the target.
#![allow(non_snake_case)]
use crate::{
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    partition_crossing_checker::PartitionCrossingChecker,
    sv_breakpoint_evidence::Evidence,
    sv_interval::SVInterval,
    sv_interval_tree::LabeledSVIntervalTree,
};
use std::collections::BTreeMap;

pub struct BreakpointDensityFilter {
    minEvidenceWeight: f64,
    minCoherentEvidenceWeight: f64,
    partitionCrossingChecker: PartitionCrossingChecker,
    evidenceTree: LabeledSVIntervalTree<Vec<Evidence>>,
    treeIndex: usize,
    listIndex: usize,
    validated: bool,
}
impl BreakpointDensityFilter {
    pub fn new(
        evidenceItr: impl IntoIterator<Item=Evidence>,
        coverage: f32,
        minEvidenceWeightPerCoverage: f64,
        minCoherentEvidenceWeightPerCoverage: f64,
        partitionCrossingChecker: PartitionCrossingChecker,
    ) -> Self {
        let mut groups: BTreeMap<SVInterval,Vec<Evidence>> = BTreeMap::new();
        for evidence in evidenceItr {
            groups.entry(evidence.getLocation()).or_default().push(evidence);
        }
        Self {
            minEvidenceWeight: minEvidenceWeightPerCoverage * f64::from(coverage),
            minCoherentEvidenceWeight: minCoherentEvidenceWeightPerCoverage * f64::from(coverage),
            partitionCrossingChecker,
            evidenceTree: LabeledSVIntervalTree::new(groups),
            treeIndex: 0,
            listIndex: 0,
            validated: false,
        }
    }
    pub fn hasEnoughOverlappers(&self, interval:SVInterval) -> bool {
        let mut targetIntervalTree = PairedStrandedIntervalTree::new();
        let mut weight = 0i32;
        for (_, group) in self.evidenceTree.overlappers(interval) {
            for item in group {
                weight = weight.wrapping_add(item.getWeight());
            }
            if f64::from(weight) >= self.minEvidenceWeight {
                return true;
            }
            for item in group {
                if let Some(target) = item.target() {
                    targetIntervalTree.put(target, ());
                }
            }
        }
        for (pair, _) in targetIntervalTree.iterator() {
            let coherent = targetIntervalTree.overlappers(pair).count() as i32;
            if f64::from(coherent) >= self.minCoherentEvidenceWeight {
                return true;
            }
        }
        false
    }
}
impl Iterator for BreakpointDensityFilter {
    type Item = Evidence;
    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let (interval, items) = self.evidenceTree.findByIndex(self.treeIndex)?;
            if self.listIndex == 0 {
                self.validated = items.iter().any(|item| item.isValidated())
                    || self.hasEnoughOverlappers(*interval);
                if !self.validated && !self.partitionCrossingChecker.onBoundary(*interval) {
                    self.treeIndex += 1;
                    continue;
                }
            }
            let mut item = items[self.listIndex];
            self.listIndex += 1;
            if self.listIndex == items.len() {
                self.treeIndex += 1;
                self.listIndex = 0;
            }
            if self.validated { item.setValidated(true); }
            return Some(item);
        }
    }
}
