//! Ordered metrics distribution for a single local Spark traversal. A
//! distributor is keyed by one field only, even at library/read-group level.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    metric_accumulation_level::MetricAccumulationLevel as Level,
    multi_level_collector::Distributor,
    multi_level_metrics::MultiLevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMReadGroupRecord};
use std::collections::BTreeSet;

pub(crate) struct MultiLevelReducibleCollector<C> {
    outputOrderedDistributors: Vec<Distributor<C>>,
}

impl<C: PerUnitMetricCollector> MultiLevelReducibleCollector<C> {
    pub(crate) fn setup(
        levels: &BTreeSet<Level>,
        groups: &[SAMReadGroupRecord],
        mut make: impl Fn(MultiLevelMetrics) -> C,
    ) -> Self {
        Self {
            outputOrderedDistributors: levels
                .iter()
                .map(|&level| Distributor::initializeFromReadGroups(level, groups, &mut make))
                .collect(),
        }
    }
    pub(crate) fn acceptRecord(
        &mut self,
        args: &C::Args<'_>,
        group: Option<&SAMReadGroupRecord>,
        mut make: impl Fn(MultiLevelMetrics) -> C,
    ) -> HtsResult<()> {
        for unit in &mut self.outputOrderedDistributors {
            // The Spark variant routes a missing read group through its
            // unknown-key path even at ALL_READS. The ordinary collector
            // overrides dispatch at this level and always accepts the read.
            if unit.level == Level::ALL_READS && group.is_none() {
                return Err(Failure(
                    3,
                    "java.lang.UnsupportedOperationException: Should not happen".into(),
                ));
            }
            unit.select(group, &mut make)?.acceptRecord(args);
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
