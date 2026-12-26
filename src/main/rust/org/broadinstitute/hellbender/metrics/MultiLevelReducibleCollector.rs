//! Ordered metrics distribution for a single local Spark traversal. A
//! distributor is keyed by one field only, even at library/read-group level.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metric_accumulation_level::MetricAccumulationLevel as Level,
    multi_level_metrics::MultiLevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMReadGroupRecord};
use std::collections::{BTreeSet, HashMap};

const UNKNOWN: &str = "unknown";
const ALL_READS_COLLECTOR_KEY: &str = "ALL_READS_COLLECTOR";

struct Distributor<C> {
    level: Level,
    indices: HashMap<String, usize>,
    collectors: Vec<C>,
}

impl<C: PerUnitMetricCollector> Distributor<C> {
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

    fn initializeFromReadGroups(
        level: Level,
        groups: &[SAMReadGroupRecord],
        make: &impl Fn(MultiLevelMetrics) -> C,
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

    fn acceptRecord(
        &mut self,
        args: &C::Args,
        group: Option<&SAMReadGroupRecord>,
        make: &impl Fn(MultiLevelMetrics) -> C,
    ) -> HtsResult<()> {
        if self.level == Level::ALL_READS {
            if group.is_none() {
                return Err(Failure(
                    3,
                    "java.lang.UnsupportedOperationException: Should not happen".into(),
                ));
            }
            self.collectors[0].acceptRecord(args);
            return Ok(());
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
        self.collectors[index].acceptRecord(args);
        Ok(())
    }
}

pub(crate) struct MultiLevelReducibleCollector<C> {
    outputOrderedDistributors: Vec<Distributor<C>>,
}

impl<C: PerUnitMetricCollector> MultiLevelReducibleCollector<C> {
    pub(crate) fn setup(
        levels: &BTreeSet<Level>,
        groups: &[SAMReadGroupRecord],
        make: impl Fn(MultiLevelMetrics) -> C,
    ) -> Self {
        Self {
            outputOrderedDistributors: levels
                .iter()
                .map(|&level| Distributor::initializeFromReadGroups(level, groups, &make))
                .collect(),
        }
    }
    pub(crate) fn acceptRecord(
        &mut self,
        args: &C::Args,
        group: Option<&SAMReadGroupRecord>,
        make: impl Fn(MultiLevelMetrics) -> C,
    ) -> HtsResult<()> {
        for unit in &mut self.outputOrderedDistributors {
            unit.acceptRecord(args, group, &make)?;
        }
        Ok(())
    }
    pub(crate) fn addAllLevelsToFile(self, file: &mut MetricsFile<C::Key>) -> HtsResult<()> {
        for unit in self.outputOrderedDistributors {
            for mut collector in unit.collectors {
                collector.finish();
                collector.addMetricsToFile(file)?;
            }
        }
        Ok(())
    }
}
