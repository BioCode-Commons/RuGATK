#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    insert_size_metrics_argument_collection::InsertSizeMetricsArgumentCollection,
    insert_size_metrics_collector_args::InsertSizeMetricsCollectorArgs,
    metrics_utils::saveMetrics,
    multi_level_metrics::MultiLevelMetrics,
    multi_level_reducible_collector::MultiLevelReducibleCollector,
    per_unit_insert_size_metrics_collector::PerUnitInsertSizeMetricsCollector,
    r_script_executor::RScriptExecutor,
    variant_walker::native::user,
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
    ) -> HtsResult<Self> {
        if inputArgs.producePlot {
            // Preserve the 4.7.0.0 diagnostic, including its mention of Python.
            crate::script_executor::ScriptExecutor::checkIfRunningInGatkLiteDocker(
                "Generating a plot requires Python, which is not available in the GATK Lite docker image.",
            ).map_err(RScriptExecutor::messageOnly)?;
        }
        let collectors = MultiLevelReducibleCollector::setup(
            &inputArgs.metricAccumulationLevel.accumulationLevels,
            header.getReadGroups(),
            |level| Self::makeChildCollector(&inputArgs, level),
        );
        Ok(Self {
            inputArgs,
            collectors,
        })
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

    // Reuse the histogram key for Spark task accounting.
    pub(crate) fn acceptRecord(
        &mut self,
        read: &SAMRecord,
    ) -> HtsResult<InsertSizeMetricsCollectorArgs> {
        let arg = Self::makeArg(read)?;
        // Borrow the RG string from an intact, checked BAM tag table. Use
        // the record's own header, as SAMRecord::getReadGroup does. Leave
        // non-scalar or already decoded tags to the original checked getter.
        let group = match read.pending_group_and_program() {
            Some((id, _)) => id.and_then(|id| read.getHeader()?.getReadGroup(id)),
            None => read
                .getReadGroup()
                .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?,
        };
        self.collectors.acceptRecord(&arg, group, |level| {
            Self::makeChildCollector(&self.inputArgs, level)
        })?;
        Ok(arg)
    }

    pub(crate) fn finish(self, file: &mut MetricsFile<i32>, inputName: &str) -> HtsResult<()> {
        self.collectors.addAllLevelsToFile(file)?;
        if file.getNumHistograms() == 0 {
            return Ok(());
        }
        saveMetrics(file, self.inputArgs.base.output)?;
        if self.inputArgs.producePlot {
            Self::writeHistogramPDF(&self.inputArgs, inputName)?;
        }
        Ok(())
    }

    fn writeHistogramPDF(
        inputArgs: &InsertSizeMetricsArgumentCollection, inputName: &str,
    ) -> HtsResult<()> {
        use ruhtsjdk::htsjdk::samtools::util::IOUtil;
        use rupicard_jdk::java::io::file::absolute;
        let histFile = std::path::Path::new(
            inputArgs.histogramPlotFile.ok_or("Missing insert-size histogram output")?
        );
        IOUtil::assertFileIsWritable(histFile)
            .map_err(|e| Failure(3, format!("{}: {e}", e.className())))?;
        let mut executor = RScriptExecutor::new();
        executor.addScript("insertSizeHistogram.R", include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/src/main/resources/org/broadinstitute/hellbender/metrics/insertSizeHistogram.R"
        )));
        executor.addArgs([
            inputArgs.base.output.to_owned(),
            absolute(histFile).map_err(user)?,
            inputName.to_owned(),
        ]);
        if let Some(width) = inputArgs.histogramWidth {
            executor.addArgs([width.to_string()]);
        }
        executor.exec(inputArgs.tmp).map_err(RScriptExecutor::messageOnly)?;
        Ok(())
    }
}
