//! Metrics are emitted in level order, then in read-group header order.
//! Prepare the per-read argument once and borrow it across all levels.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metric_accumulation_level::MetricAccumulationLevel as Level,
    multi_level_metrics::MultiLevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile, reference::ReferenceSequence, SAMReadGroupRecord, SAMRecord,
};
use std::collections::{BTreeSet, HashMap};

pub const UNKNOWN: &str = "unknown";
const ALL_READS_COLLECTOR_KEY: &str = "ALL_READS_COLLECTOR";

pub(crate) struct Distributor<C> {
    pub(crate) level: Level,
    indices: HashMap<String, usize>,
    pub(crate) collectors: Vec<C>,
}

impl<C> Distributor<C> {
    fn getKey(level: Level, rg: &SAMReadGroupRecord) -> Option<&str> {
        match level {
            Level::ALL_READS => Some(ALL_READS_COLLECTOR_KEY),
            Level::SAMPLE => rg.getSample(),
            Level::LIBRARY => rg.getLibrary(),
            Level::READ_GROUP => rg.getPlatformUnit(),
        }
    }

    fn fields(level: Level, rg: Option<&SAMReadGroupRecord>) -> MultiLevelMetrics {
        let sample = || rg.map_or(Some(UNKNOWN), SAMReadGroupRecord::getSample);
        let library = || rg.map_or(Some(UNKNOWN), SAMReadGroupRecord::getLibrary);
        let platform = || rg.map_or(Some(UNKNOWN), SAMReadGroupRecord::getPlatformUnit);
        match level {
            Level::ALL_READS => MultiLevelMetrics::default(),
            Level::SAMPLE => MultiLevelMetrics::new(sample(), None, None),
            Level::LIBRARY => MultiLevelMetrics::new(sample(), library(), None),
            Level::READ_GROUP => MultiLevelMetrics::new(sample(), library(), platform()),
        }
    }

    pub(crate) fn initializeFromReadGroups(
        level: Level,
        groups: &[SAMReadGroupRecord],
        make: &mut impl FnMut(MultiLevelMetrics) -> C,
    ) -> Self {
        let mut unit = Self {
            level,
            indices: HashMap::new(),
            collectors: Vec::new(),
        };
        if level == Level::ALL_READS {
            unit.collectors.push(make(MultiLevelMetrics::default()));
            return unit;
        }
        // Java preinitializes a LinkedHashMap, whose null key is distinct
        // from the "unknown" bucket created when a read lacks that field.
        let mut seenNull = false;
        for group in groups {
            if let Some(key) = Self::getKey(level, group) {
                if unit.indices.contains_key(key) {
                    continue;
                }
                unit.indices.insert(key.to_owned(), unit.collectors.len());
            } else if seenNull {
                continue;
            } else {
                seenNull = true;
            }
            unit.collectors.push(make(Self::fields(level, Some(group))));
        }
        unit
    }

    pub(crate) fn select(
        &mut self,
        group: Option<&SAMReadGroupRecord>,
        make: &mut impl FnMut(MultiLevelMetrics) -> C,
    ) -> HtsResult<&mut C> {
        if self.level == Level::ALL_READS {
            return Ok(&mut self.collectors[0]);
        }
        let key = group
            .and_then(|rg| Self::getKey(self.level, rg))
            .unwrap_or(UNKNOWN);
        let index = match self.indices.get(key) {
            Some(&i) => i,
            None if key==UNKNOWN => {
                let i = self.collectors.len();
                self.collectors.push(make(Self::fields(self.level,None)));
                self.indices.insert(key.to_owned(),i);
                i
            }
            None => return Err(Failure(3,format!(
                "org.broadinstitute.hellbender.exceptions.GATKException: Could not find collector for {key}"
            ))),
        };
        Ok(&mut self.collectors[index])
    }
}

/// Maps the input into the argument shared by all per-unit collectors.
/// The returned value can borrow both inputs for the current call.
pub trait MakeArg {
    type Arg<'r>;
    fn makeArg<'r>(
        &mut self,
        record: &'r SAMRecord,
        refSeq: Option<&'r ReferenceSequence>,
    ) -> Self::Arg<'r>;
}

pub struct MultiLevelCollector<C, F, A> {
    outputOrderedDistributors: Vec<Distributor<C>>,
    makeChildCollector: F,
    args: A,
}

impl<C, F, A> MultiLevelCollector<C, F, A>
where
    A: MakeArg,
    C: for<'r> PerUnitMetricCollector<Args<'r> = A::Arg<'r>>,
    F: FnMut(MultiLevelMetrics) -> C,
{
    pub fn setup(
        levels: &BTreeSet<Level>,
        groups: &[SAMReadGroupRecord],
        makeChildCollector: F,
    ) -> Self
    where
        A: Default,
    {
        Self::setupWithArgs(levels, groups, makeChildCollector, A::default())
    }

    pub fn setupWithArgs(
        levels: &BTreeSet<Level>,
        groups: &[SAMReadGroupRecord],
        mut makeChildCollector: F,
        args: A,
    ) -> Self {
        let outputOrderedDistributors = levels
            .iter()
            .map(|&level| {
                Distributor::initializeFromReadGroups(level, groups, &mut makeChildCollector)
            })
            .collect();
        Self {
            outputOrderedDistributors,
            makeChildCollector,
            args,
        }
    }

    pub fn acceptRecord(
        &mut self,
        record: &SAMRecord,
        refSeq: Option<&ReferenceSequence>,
    ) -> HtsResult<()> {
        let arg = self.args.makeArg(record, refSeq);
        if self.outputOrderedDistributors.is_empty() {
            return Ok(());
        }
        let group = record
            .getReadGroup()
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        for unit in &mut self.outputOrderedDistributors {
            unit.select(group, &mut self.makeChildCollector)?
                .acceptRecord(&arg);
        }
        Ok(())
    }

    pub fn finish(&mut self) {
        for unit in &mut self.outputOrderedDistributors {
            for collector in &mut unit.collectors {
                collector.finish();
            }
        }
    }

    pub fn getAllReadsCollector(&self) -> Option<&C> {
        self.outputOrderedDistributors
            .first()
            .filter(|u| u.level == Level::ALL_READS)?
            .collectors
            .first()
    }

    pub fn addAllLevelsToFile(self, file: &mut MetricsFile<C::Key>) -> HtsResult<()> {
        for unit in self.outputOrderedDistributors {
            for collector in unit.collectors {
                collector.addMetricsToFile(file)?;
            }
        }
        Ok(())
    }
}
