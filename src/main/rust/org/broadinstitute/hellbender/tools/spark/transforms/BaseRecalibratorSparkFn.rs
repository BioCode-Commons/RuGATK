//! Local map-partition pass. With BAQ disabled all events have integral
//! counts, so independent partitions add the same observations and errors.
use crate::{
    base_recalibration_engine::native::{BaseRecalibrationEngine, Execution, Tables},
    failure::{Failure, HtsResult},
    gatk_report::GATKReport,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    join_reads_with_variants::JoinReadsWithVariants,
    recalibration_arguments::RecalibrationArgumentCollection,
    reference_context_native::ReferenceContext,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{SAMRecord, SBIIndex},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::collections::BTreeMap;

struct Partitions {
    count: usize,
    split: u64,
    indexed: Vec<(u64, usize)>,
    current: Option<usize>,
    partials: BTreeMap<usize, Tables>,
}
impl Partitions {
    fn for_bam(args: &ParsedArguments) -> HtsResult<Option<Self>> {
        let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        let path = input.toPath().map_err(user)?;
        let length = path.metadata().map_err(user)?.len();
        let nio = args.get("use-nio") == Some("true");
        let split = match (nio, bamPartitionSplitSize(args)?) {
            (true, n) if n > 0 => n as u64,
            (true, _) => 128 << 20,
            (false, n) if n > 0 => (n as u64).min(32 << 20),
            (false, _) => 32 << 20,
        };
        // Hadoop FileInputFormat keeps the last partial split with the
        // previous one when it would add at most 10% to its size.
        let full = length / split;
        let tail = length % split;
        let count = full + u64::from(tail > 0 && (nio || tail * 10 > split));
        if count <= 1 {
            return Ok(None);
        }
        if !input.isBam() {
            return Err(Failure(69, "Partitioned BAQ requires BAM input.".into()));
        }
        let mut indexed = Vec::new();
        let mut sbi = path.as_os_str().to_owned();
        sbi.push(".sbi");
        if std::path::Path::new(&sbi).is_file() {
            let index = SBIIndex::load(&sbi).map_err(user)?;
            for partition in 0..count {
                let start = partition * split;
                let end = if partition + 1 == count {
                    length
                } else {
                    start + split
                };
                if let Some(chunk) = index.getChunk(start as i64, end as i64).map_err(user)? {
                    indexed.push((chunk.getChunkStart() as u64, partition as usize));
                }
            }
        }
        Ok(Some(Self {
            count: count as usize,
            split,
            indexed,
            current: None,
            partials: BTreeMap::new(),
        }))
    }
    fn start_read(
        &mut self,
        read: &SAMRecord,
        engine: &mut BaseRecalibrationEngine,
    ) -> HtsResult<()> {
        let offset = read
            .getFileSource()
            .and_then(|s| s.getFilePointer())
            .ok_or_else(|| Failure(69, "Missing BAM source offset for BAQ partition".into()))?
            .getFirstOffset() as u64;
        let part = if self.indexed.is_empty() {
            (((offset >> 16) / self.split) as usize).min(self.count - 1)
        } else {
            let i = self.indexed.partition_point(|&(first, _)| first <= offset);
            self.indexed[i.saturating_sub(1)].1
        };
        if self.current == Some(part) {
            return Ok(());
        }
        if let Some(previous) = self.current.replace(part) {
            if previous > part {
                return Err(Failure(69, "BAQ requires ordered input partitions.".into()));
            }
            self.partials.insert(previous, engine.takeTables());
        }
        Ok(())
    }
    fn tree_aggregate(mut self, engine: &mut BaseRecalibrationEngine) {
        let Some(last) = self.current else { return };
        if self.partials.is_empty() {
            return;
        }
        self.partials.insert(last, engine.takeTables());
        // Spark treeAggregate uses depth = max(1, floor(log2(N))) and
        // scale = max(2, ceil(N^(1/depth))). For integer N >= 2 the
        // latter is 2 on exact powers of two and 3 everywhere else.
        let scale = if self.count.is_power_of_two() { 2 } else { 3 };
        while self.count > scale + self.count.div_ceil(scale) {
            self.count /= scale;
            let mut combined = BTreeMap::new();
            for (i, tables) in self.partials {
                match combined.entry(i % self.count) {
                    std::collections::btree_map::Entry::Vacant(e) => {
                        e.insert(tables);
                    }
                    std::collections::btree_map::Entry::Occupied(mut e) => {
                        e.get_mut().inPlaceCombine(tables)
                    }
                }
            }
            self.partials = combined;
        }
        if let Some(result) = self.partials.into_values().reduce(|mut a, b| {
            a.inPlaceCombine(b);
            a
        }) {
            engine.setTables(result);
        }
    }
}
pub(crate) fn apply(
    ctx: GATKSparkTool,
    path: &std::path::Path,
    mut sites: JoinReadsWithVariants,
    options: &RecalibrationArgumentCollection,
    args: &ParsedArguments,
) -> HtsResult<GATKReport> {
    let mut reads = ctx.reads.ok_or("Missing reads")?;
    let mut partitions = if options.enableBAQ {
        Partitions::for_bam(args)?
    } else {
        None
    };
    if partitions.is_some() {
        if reads.readNameGrouped {
            return Err(Failure(
                69,
                "Partitioned BAQ requires coordinate-ordered reads.".into(),
            ));
        }
        reads.includeFileSource()?;
    }
    let mut reference = ReferenceContext::new(path)?;
    let mut engine =
        BaseRecalibrationEngine::new(options, reads.getHeader(), Execution::SparkWorker)?;
    let pass = reads.forEachOwnedRead(
        ctx.filters,
        ctx.intervals.as_deref(),
        ctx.unmapped,
        |read| {
            if let Some(parts) = partitions.as_mut() {
                parts.start_read(&read, &mut engine)?;
            }
            let known = sites.getVariantsOverlappingRead(&read)?;
            engine.processRead(read, &mut reference, known)
        },
    );
    let close_sites = sites.close();
    let close_ref = reference.close();
    pass?;
    close_sites?;
    close_ref?;
    if let Some(parts) = partitions {
        parts.tree_aggregate(&mut engine);
    }
    engine.finalizeData()
}
