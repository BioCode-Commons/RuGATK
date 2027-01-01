//! Lifecycle of one local Spark metrics collector.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_spark_tool::GATKSparkTool};
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SortOrder};

pub(crate) trait MetricsCollectorSpark: Sized {
    type Inputs;
    fn getExpectedSortOrder() -> SortOrder {
        SortOrder::coordinate
    }
    fn initialize(
        args: Self::Inputs,
        header: &SAMFileHeader,
        defaultHeaders: &[String],
    ) -> HtsResult<Self>;
    fn acceptRecord(&mut self, read: &SAMRecord) -> HtsResult<()>;
    fn acceptRecordWithResults(
        &mut self,
        read: &SAMRecord,
        _results: Option<&mut TaskResults>,
    ) -> HtsResult<()> {
        self.acceptRecord(read)
    }
    fn collectMetrics(
        &mut self,
        ctx: GATKSparkTool<'_>,
        mut results: Option<&mut TaskResults>,
    ) -> HtsResult<()> {
        let reads = ctx.reads.ok_or("Missing reads")?;
        reads.forEachRead(
            ctx.filters,
            ctx.intervals.as_deref(),
            ctx.unmapped,
            |read| self.acceptRecordWithResults(read, results.as_deref_mut()),
        )
    }
    fn saveMetrics(self, inputBaseName: &str) -> HtsResult<()>;
}

// Spark 4 serializes a DirectTaskResult for each completed task. An action
// has its own running total. The isEmpty probe, reduce and aggregate are
// separate actions even when the local reader fuses their input traversals.
use crate::{
    failure::Failure,
    insert_size_metrics_collector_args::InsertSizeMetricsCollectorArgs,
    reads_spark_source::{IndexedBamSplits, ReadsSparkSource},
    sam_record_serializer::SAMRecordSerializer,
    sv_read_metadata::KryoOutput,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{io::{HtsPath, IOPath}, samtools::PairOrientation};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::collections::HashSet;

pub(crate) struct TaskResults {
    limit: u64,
    partitions: usize,
    insert: Option<InsertResults>,
}

struct InsertResults {
    split: u64,
    indexed: Option<IndexedBamSplits>,
    fixed: u64,
    first: Option<u64>,
    partition: usize,
    bins: HashSet<(i32, u8)>,
    completed: Vec<(usize, usize)>,
}

fn kryoStrings(values: &[&str]) -> HtsResult<u64> {
    let mut bytes = Vec::new();
    let mut writer = KryoOutput::new(&mut bytes);
    let error = |e: std::io::Error| Failure(3, e.to_string());
    for s in values {
        writer.writeString(Some(s)).map_err(error)?;
    }
    writer.flush().map_err(error)?;
    Ok(bytes.len() as u64)
}

fn displayBytes(bytes: u64) -> String {
    let mut divisor = 1u64;
    let mut unit = "B";
    for next in ["KiB", "MiB", "GiB", "TiB", "PiB", "EiB"] {
        if bytes < 2048 * divisor { break; }
        divisor *= 1024;
        unit = next;
    }
    // Spark formats one decimal using HALF_UP.
    let tenths = (10 * u128::from(bytes) + u128::from(divisor / 2)) / u128::from(divisor);
    format!("{}.{} {unit}", tenths / 10, tenths % 10)
}

impl TaskResults {
    pub(crate) fn prepare(
        limit: Option<u64>, ctx: &mut GATKSparkTool<'_>, args: &ParsedArguments,
        insert: bool, multiple: bool,
    ) -> HtsResult<Option<Self>> {
        let Some(limit) = limit else { return Ok(None) };
        let unsupported = || Failure(69, "Unsupported local Spark property: spark.driver.maxResultSize".into());
        if ctx.javaSerializer || ctx.intervals.is_some() || ctx.unmapped {
            return Err(unsupported());
        }
        let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        if !input.isBam() { return Err(unsupported()); }
        let path = input.toPath().map_err(user)?;
        let length = path.metadata().map_err(user)?.len();
        let (split, partitions) = ReadsSparkSource::bamPartitionLayout(
            length, crate::gatk_spark_tool::bamPartitionSplitSize(args)?,
            args.get("use-nio") == Some("true"),
        );
        let insert = if insert {
            if args.values("metric-accumulation-level").iter().any(|v| v != "ALL_READS") {
                return Err(unsupported());
            }
            let output = args.get("output").ok_or("Missing metrics output")?;
            let paths = if multiple {
                kryoStrings(&[&format!("{output}.insertSizeMetrics.txt"), &format!("{output}.insertSizeMetrics.pdf")])?
            } else {
                kryoStrings(&[output, args.get("histogram-plot-file").ok_or("Missing histogram plot")?])?
            };
            let width = if !multiple && args.get("width").is_some_and(|w| w != "null") {
                // The argument and the per-unit collector both carry the boxed integer.
                2 * 4
            } else { 0 };
            let mut indexed = None;
            if partitions > 1 {
                let reads = ctx.reads.as_mut().ok_or("Missing reads")?;
                reads.includeFileSource()?;
                let mut sbi = path.as_os_str().to_owned();
                sbi.push(".sbi");
                if std::path::Path::new(&sbi).is_file() {
                    indexed = Some(IndexedBamSplits::open(std::path::Path::new(&sbi), length, split, partitions)?);
                }
            }
            // Fixed fields of the pinned collector graph. The first group ends
            // before the first TreeMap entry. The suffix excludes both paths
            // and the one-time Histogram$Bin descriptor.
            let fixed = 422 + 434 + paths + width;
            Some(InsertResults {split, indexed, fixed, first: None, partition: 0,
                bins: HashSet::new(), completed: Vec::new()})
        } else { None };
        Ok(Some(Self {limit, partitions, insert}))
    }

    pub(crate) fn observe(
        &mut self,
        read: &SAMRecord,
        args: &InsertSizeMetricsCollectorArgs,
    ) -> HtsResult<()> {
        let Some(state) = &mut self.insert else { return Ok(()) };
        if state.first.is_none() {
            // isEmpty uses take(1). The array and registered adapter tags
            // precede a headerless record. Serialize a copy for this probe.
            let mut data = Vec::new();
            SAMRecordSerializer::new().write(&mut data, &mut read.clone())?;
            state.first = Some(data.len() as u64 + 6);
        }
        let part = match &mut state.indexed {
            Some(index) => index.partition(read)?,
            None => ReadsSparkSource::bamPartitionIndex(read, state.split, self.partitions)?,
        };
        if part != state.partition {
            state.completed.push((state.partition, state.bins.len()));
            state.bins.clear();
            state.partition = part;
        }
        let orientation = match args.getPairOrientation() {
            PairOrientation::FR => 0,
            PairOrientation::TANDEM => 1,
            PairOrientation::RF => 2,
        };
        state.bins.insert((args.getInsertSize(), orientation));
        Ok(())
    }

    fn charge(&self, count: usize, bytes: u64) -> HtsResult<()> {
        if bytes <= self.limit { return Ok(()) }
        Err(Failure(3, format!(
            "org.apache.spark.SparkException: Job aborted due to stage failure: Total size of serialized results of {count} tasks ({}) is bigger than spark.driver.maxResultSize ({})",
            displayBytes(bytes), displayBytes(self.limit),
        )))
    }

    fn wireSize(body: u64) -> u64 {
        // One ChunkedByteBuffer chunk, its byte length and the accumulator
        // count are inside ObjectOutputStream's 1024-byte block records.
        // The serializer tags, accumulator objects and executor metrics outside
        // the blocks occupy 1052 bytes with all nine standard local counters.
        let block = body + 3 * 4;
        let tail = match block % 1024 { 0 => 0, 1..=255 => 2, _ => 5 };
        1052 + block + 5 * (block / 1024) + tail
    }

    // TaskResultGetter charges only valueByteBuffer.size for direct results.
    // An indirect result carries its full serialized size, including when
    // the executor drops an oversized result and only sends the descriptor.
    fn resultSize(&self, body: u64) -> u64 {
        const MAX_DIRECT_RESULT_SIZE: u64 = 1 << 20;
        let wire = Self::wireSize(body);
        if wire > self.limit || wire > MAX_DIRECT_RESULT_SIZE { wire } else { body }
    }

    pub(crate) fn check(&self, insert: bool) -> HtsResult<()> {
        if !insert {
            // QualityYieldMetrics has three int, eight long, and two boolean
            // fields. Kryo's class name plus class, id and reference tags.
            let name = "org.broadinstitute.hellbender.metrics.QualityYieldMetrics";
            let n = self.resultSize(name.len() as u64 + 3 + 3 * 4 + 8 * 8 + 2);
            let count = (self.partitions as u64).min(self.limit / n + 1);
            return self.charge(count as usize, n * count);
        }
        let state = self.insert.as_ref().ok_or("Missing insert size result")?;
        if let Some(first) = state.first {
            self.charge(1, self.resultSize(first))?;
        } else {
            // The collector's usual no-valid-reads exception comes after isEmpty.
            return self.charge(1, self.resultSize(4));
        }
        let mut chunks = state.completed.iter().copied()
            .chain(std::iter::once((state.partition, state.bins.len()))).peekable();
        let mut total = 0;
        for part in 0..self.partitions {
            let count = chunks.next_if(|&(i, _)| i == part).map_or(0, |(_, n)| n);
            let descriptor = if count == 0 { 0 } else {
                "htsjdk.samtools.util.Histogram$Bin".len() as u64
            };
            // Integer key, class/id/reference, repeated bin key and double value.
            let body = state.fixed + descriptor + count as u64 * (5 + 3 + 5 + 8);
            total += self.resultSize(body);
            self.charge(part + 1, total)?;
        }
        Ok(())
    }
}
