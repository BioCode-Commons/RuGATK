//! A pair of breakpoint intervals and the distinct templates supporting it.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    paired_stranded_intervals::PairedStrandedIntervals,
    stranded_interval::StrandedInterval,
};
use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::JdkUnsupported},
    util::hash_set::HashSet,
};
use std::fmt;

pub struct EvidenceTargetLink {
    pub(crate) source: StrandedInterval,
    pub(crate) target: StrandedInterval,
    pub(crate) splitReads: i32,
    pub(crate) readPairs: i32,
    readPairTemplateNames: HashSet<JStr>,
    splitReadTemplateNames: HashSet<JStr>,
}

pub(crate) fn unsupported(e: JdkUnsupported) -> Failure {
    Failure(69, format!("Unsupported JDK template-name set: {e:?}"))
}

fn names(set: &HashSet<JStr>) -> HtsResult<String> {
    let mut result = String::new();
    for (index, name) in set.iter().map_err(unsupported)?.enumerate() {
        if index != 0 {
            result.push(',');
        }
        result.push_str(&name.to_rust_string().map_err(|e| Failure(69,e.to_string()))?);
    }
    Ok(result)
}

impl EvidenceTargetLink {
    pub fn new(
        source: StrandedInterval, target: StrandedInterval, splitReads: i32, readPairs: i32,
        readPairTemplateNames: HashSet<JStr>, splitReadTemplateNames: HashSet<JStr>,
    ) -> Self {
        let (source, target) = if source.getInterval().isUpstreamOf(target.getInterval()) {
            (source, target)
        } else {
            (target, source)
        };
        Self {source, target, splitReads, readPairs, readPairTemplateNames, splitReadTemplateNames}
    }

    pub fn getReadPairTemplateNames(&self) -> &HashSet<JStr> { &self.readPairTemplateNames }
    pub fn getSplitReadTemplateNames(&self) -> &HashSet<JStr> { &self.splitReadTemplateNames }
    pub fn getSplitReads(&self) -> i32 { self.splitReads }
    // At Spark collect(), Kryo CollectionSerializer reconstructs each
    // non-singleton HashSet by adding keys in wire order to an empty set.
    // This differs from the presized HashSet(Collection) used by cluster().
    // BEDPE fields preserve the resulting bucket order.
    pub(crate) fn afterCollect(mut self) -> HtsResult<Self> {
        for names in [&mut self.readPairTemplateNames, &mut self.splitReadTemplateNames] {
            if names.size().map_err(unsupported)? > 1 {
                let mut received = HashSet::new();
                received.addAll(names.iter().map_err(unsupported)?.cloned()).map_err(unsupported)?;
                *names = received;
            }
        }
        Ok(self)
    }
    pub fn getReadPairs(&self) -> i32 { self.readPairs }
    pub fn getPairedStrandedIntervals(&self) -> PairedStrandedIntervals {
        PairedStrandedIntervals::new(self.source, self.target)
    }
    pub fn isImpreciseDeletion(&self) -> bool {
        self.source.getInterval().getContig() == self.target.getInterval().getContig()
            && self.source.getStrand() && !self.target.getStrand()
    }
    pub fn getDistance(&self) -> i32 {
        let (left, right) = (self.source.getInterval(), self.target.getInterval());
        if left.getContig() != right.getContig() {
            -1
        } else {
            right.getStart().wrapping_sub(left.getEnd())
        }
    }
    fn getId(&self, sourceName: &str, targetName: &str) -> String {
        let (left, right) = (self.source.getInterval(), self.target.getInterval());
        let orientation = |s: bool| if s { 'P' } else { 'M' };
        format!("{}_{}_{}_{}_{}_{}_{}{}_{}_{}",
            sourceName, left.getStart()-1, left.getEnd(),
            targetName, right.getStart()-1, right.getEnd(),
            orientation(self.source.getStrand()), orientation(self.target.getStrand()),
            self.splitReads, self.readPairs)
    }
    pub fn toBedpeString(&self, dictionary: &SAMSequenceDictionary) -> HtsResult<String> {
        let (left, right) = (self.source.getInterval(), self.target.getInterval());
        let contig = |id| dictionary.getSequenceByIndex(id)
            .and_then(|s| s.getSequenceName())
            .ok_or_else(|| Failure(3,format!("Unknown contig ID {id}")));
        let sourceName = contig(left.getContig())?;
        let targetName = contig(right.getContig())?;
        let sign = |s: bool| if s { '+' } else { '-' };
        Ok(format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tSR:{}\tRP:{}",
            sourceName, left.getStart()-1, left.getEnd(), targetName,
            right.getStart()-1, right.getEnd(), self.getId(sourceName,targetName),
            self.readPairs.wrapping_add(self.splitReads), sign(self.source.getStrand()),
            sign(self.target.getStrand()), names(&self.splitReadTemplateNames)?,
            names(&self.readPairTemplateNames)?))
    }

    pub fn hashCode(&self) -> i32 {
        self.getPairedStrandedIntervals().hashCode().wrapping_mul(31)
            .wrapping_add(self.splitReads).wrapping_mul(31).wrapping_add(self.readPairs)
    }
}
impl PartialEq for EvidenceTargetLink {
    fn eq(&self, other: &Self) -> bool {
        self.splitReads == other.splitReads && self.readPairs == other.readPairs
            && self.source == other.source && self.target == other.target
    }
}
impl Eq for EvidenceTargetLink {}
impl fmt::Display for EvidenceTargetLink {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f,"EvidenceTargetLink{{source={}, target={}, splitReads={}, readPairs={}}}",
            self.source,self.target,self.splitReads,self.readPairs)
    }
}
