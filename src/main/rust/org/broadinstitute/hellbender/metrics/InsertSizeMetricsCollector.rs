#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    insert_size_metrics_argument_collection::InsertSizeMetricsArgumentCollection,
    insert_size_metrics_collector_args::InsertSizeMetricsCollectorArgs,
    metrics_utils::saveMetrics,
    multi_level_metrics::MultiLevelMetrics,
    multi_level_reducible_collector::MultiLevelReducibleCollector,
    per_unit_insert_size_metrics_collector::PerUnitInsertSizeMetricsCollector,
};
use ruhtsjdk::htsjdk::samtools::{metrics::MetricsFile, SAMFileHeader, SAMRecord, SamPairUtil};

pub(crate) fn getDefaultReadFilters() -> &'static [&'static str] {
    &[
        "WellformedReadFilter",
        "MappedReadFilter",
        "PairedReadFilter",
        "NonZeroFragmentLengthReadFilter",
        "FirstOfPairReadFilter",
        "ProperlyPairedReadFilter",
        "NotDuplicateReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotSupplementaryAlignmentReadFilter",
        "MappingQualityReadFilter",
    ]
}

pub(crate) struct InsertSizeMetricsCollector<'a> {
    inputArgs: InsertSizeMetricsArgumentCollection<'a>,
    collectors: MultiLevelReducibleCollector<PerUnitInsertSizeMetricsCollector>,
}

impl<'a> InsertSizeMetricsCollector<'a> {
    pub(crate) fn initialize(
        inputArgs: InsertSizeMetricsArgumentCollection<'a>,
        header: &SAMFileHeader,
    ) -> Self {
        let collectors = MultiLevelReducibleCollector::setup(
            &inputArgs.metricAccumulationLevel.accumulationLevels,
            header.getReadGroups(),
            |level| Self::makeChildCollector(&inputArgs, level),
        );
        Self {
            inputArgs,
            collectors,
        }
    }

    fn makeChildCollector(
        args: &InsertSizeMetricsArgumentCollection,
        level: MultiLevelMetrics,
    ) -> PerUnitInsertSizeMetricsCollector {
        PerUnitInsertSizeMetricsCollector::new(
            level,
            f64::from(args.minimumPct),
            args.maxMADTolerance,
            args.histogramWidth,
        )
    }

    fn makeArg(read: &SAMRecord) -> HtsResult<InsertSizeMetricsCollectorArgs> {
        let insertSize = read.getInferredInsertSize().wrapping_abs();
        let orientation = SamPairUtil::getPairOrientation(read)
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        Ok(InsertSizeMetricsCollectorArgs::new(insertSize, orientation))
    }

    pub(crate) fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()> {
        let arg = Self::makeArg(read)?;
        let group = read
            .getReadGroup()
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        self.collectors.acceptRecord(&arg, group, |level| {
            Self::makeChildCollector(&self.inputArgs, level)
        })
    }

    pub(crate) fn finish(self, file: &mut MetricsFile<i32>) -> HtsResult<()> {
        self.collectors.addAllLevelsToFile(file)?;
        if file.getNumHistograms() == 0 {
            return Ok(());
        }
        saveMetrics(file, self.inputArgs.base.output)
    }
}
