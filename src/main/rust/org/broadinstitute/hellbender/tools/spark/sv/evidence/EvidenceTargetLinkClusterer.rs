//! Combine the first overlapping evidence link, with per-type template deduplication.
#![allow(non_snake_case)]
use crate::{
    evidence_target_link::{unsupported, EvidenceTargetLink},
    failure::{Failure, HtsResult},
    paired_stranded_interval_tree::PairedStrandedIntervalTree,
    paired_stranded_intervals::PairedStrandedIntervals,
    stranded_interval::StrandedInterval,
};
use rupicard_jdk::java::{lang::j_str::JStr, util::hash_set::HashSet};

pub struct EvidenceTargetLinkClusterer;

impl EvidenceTargetLinkClusterer {
    /// Input pairs have already passed hasDistalTargets at the configured MAPQ.
    /// One invocation corresponds to one Spark partition.
    pub fn cluster<'a>(
        targets: impl IntoIterator<Item=(PairedStrandedIntervals, bool, &'a str)>,
    ) -> HtsResult<Vec<EvidenceTargetLink>> {
        let mut currentLinks = PairedStrandedIntervalTree::<EvidenceTargetLink>::new();
        for (pair, split, template) in targets {
            let name = JStr::from(template);
            let mut source = pair.getLeft();
            let mut target = pair.getRight();
            if !source.getInterval().isUpstreamOf(target.getInterval()) {
                std::mem::swap(&mut source, &mut target);
            }
            let query = PairedStrandedIntervals::new(source,target);
            let mut nSplit = i32::from(split);
            let mut nPair = i32::from(!split);
            let mut pairs = HashSet::new();
            let mut splits = HashSet::new();
            let found = currentLinks.overlappers(query).next();
            if let Some((key, link)) = found {
                let previous = if split {
                    link.getSplitReadTemplateNames()
                } else {
                    link.getReadPairTemplateNames()
                };
                if previous.contains(&name).map_err(unsupported)? {
                    continue;
                }
                let intersect = |a: StrandedInterval, b: StrandedInterval| {
                    let span = a.getInterval().intersect(b.getInterval())
                        .ok_or_else(|| Failure(3,"Expected overlapping evidence intervals.".into()))?;
                    Ok::<_, Failure>(StrandedInterval::new(span, a.getStrand()))
                };
                source = intersect(link.source,source)?;
                target = intersect(link.target,target)?;
                nSplit = nSplit.wrapping_add(link.splitReads);
                nPair = nPair.wrapping_add(link.readPairs);
                // HashSet(Collection) re-sizes based on the current count.
                // Recreate both sets in Java iteration order, including the
                // unchanged set: the order is directly observable in BEDPE.
                pairs = HashSet::fromCollection(
                    link.getReadPairTemplateNames().iter().map_err(unsupported)?.cloned()
                ).map_err(unsupported)?;
                splits = HashSet::fromCollection(
                    link.getSplitReadTemplateNames().iter().map_err(unsupported)?.cloned()
                ).map_err(unsupported)?;
                currentLinks.remove(key);
            }
            if split {
                splits.add(name).map_err(unsupported)?;
            } else {
                pairs.add(name).map_err(unsupported)?;
            }
            let link = EvidenceTargetLink::new(source, target, nSplit, nPair, pairs, splits);
            currentLinks.put(link.getPairedStrandedIntervals(), link);
        }
        Ok(currentLinks.intoValues().collect())
    }
}
