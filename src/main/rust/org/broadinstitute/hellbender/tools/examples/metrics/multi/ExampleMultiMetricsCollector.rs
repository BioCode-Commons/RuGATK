use super::{
    multi_args::ExampleMultiMetricsArgumentCollection, unit::PerUnitExampleMultiMetricsCollector,
};
use crate::{
    failure::{Failure, HtsResult},
    multi_level_reducible_collector::MultiLevelReducibleCollector,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMFileHeader, SAMRecord};
pub(super) struct ExampleMultiMetricsCollector {
    units: MultiLevelReducibleCollector<PerUnitExampleMultiMetricsCollector>,
}
impl ExampleMultiMetricsCollector {
    pub(super) fn initialize(
        input: &ExampleMultiMetricsArgumentCollection<'_>,
        header: &SAMFileHeader,
    ) -> Self {
        Self {
            units: MultiLevelReducibleCollector::setup(
                &input.level.accumulationLevels,
                header.getReadGroups(),
                PerUnitExampleMultiMetricsCollector::new,
            ),
        }
    }
    pub(super) fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let group = read
            .getReadGroup()
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        self.units.acceptRecord(
            &super::unit_args::PerUnitExampleMultiMetricsCollectorArgs,
            group,
            PerUnitExampleMultiMetricsCollector::new,
        )
    }
    pub(super) fn finish(self, file: &mut MetricsFile<i32>) -> HtsResult<()> {
        self.units.addAllLevelsToFile(file)
    }
}
