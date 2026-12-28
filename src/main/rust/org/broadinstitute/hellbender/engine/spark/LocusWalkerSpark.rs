//! Local execution of LocusWalkerSpark's unpadded, non-downsampled shards.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    locus_walker_native::{traverseShards, LocusWalker},
    read_walker_native::{sam::ResolvedReadFilters, Predicate, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{QueryInterval, SAMSequenceDictionary},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{path::Path, thread};

pub(crate) const FIELDS: &[Spec<'static>] = &[
    Spec::new(crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME, "", false, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    Spec::new("read-shard-size", "read-shard-size", false, false),
    Spec::new("shuffle", "shuffle", true, false),
];

pub(crate) struct LocusWalkerSpark {
    readShardSize: i32,
    bamPartitionSplitSize: i32,
    shuffle: bool,
    workers: usize,
}

impl LocusWalkerSpark {
    pub(crate) fn new(args: &ParsedArguments, readShardSize: i32, workers: usize) -> Self {
        Self {
            readShardSize,
            bamPartitionSplitSize: 0,
            shuffle: args.get("shuffle") == Some("true"),
            workers,
        }
    }

    pub(crate) fn withBamPartitionSplitSize(mut self, size: i32) -> Self {
        self.bamPartitionSplitSize = size;
        self
    }

    pub(crate) fn getDownsamplingInfo(&self, maxDepthPerSample: i32) -> HtsResult<()> {
        if maxDepthPerSample < 0 {
            return Err(Failure(1,format!("Argument max-depth-per-sample has a bad value: {maxDepthPerSample}. should be a positive number")));
        }
        if maxDepthPerSample > 0 {
            return Err(Failure(
                69,
                "LocusWalkerSpark downsampling is not available.".into(),
            ));
        }
        Ok(())
    }

    // Disq receives the reads path, not the inherited --read-index value.
    // Use the same companion-index discovery on the driver and all workers.
    pub(crate) fn openReads<'a, 'p>(
        args: &'a ParsedArguments<'_>, path: impl Into<Option<&'p Path>>,
    ) -> HtsResult<ReadsPathDataSource<'a>> {
        let stringency = args.get("read-validation-stringency").unwrap_or("SILENT");
        let mut source = ReadsPathDataSource::newWithReadIndices(
            args, path.into(), true, Some(stringency), &[],
        )?;
        if stringency == "STRICT" {
            source.prepare_packed_bam_queries();
        }
        Ok(source)
    }

    pub(crate) fn checkEmptyReadExtents(&self, args: &ParsedArguments<'_>) -> HtsResult<()> {
        if self.shuffle {
            return Ok(());
        }
        // SparkSharder assigns an unmatched interval to the last read extent.
        // With no extents the index is -1. The array belongs to the input
        // partitions, independent of the thread count or the locus shards.
        let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        let partitions = if input.isBam() {
            let length = input.toPath().map_err(user)?.metadata().map_err(user)?.len();
            crate::reads_spark_source::ReadsSparkSource::bamPartitionLayout(
                length,
                self.bamPartitionSplitSize,
                args.get("use-nio") == Some("true"),
            ).1
        } else {
            1
        };
        Err(Failure(3, format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length {partitions}"
        )))
    }

    // Each requested interval starts a new unpadded shard sequence.
    pub(crate) fn getAlignments(
        &self,
        intervals: &[SimpleInterval],
        dictionary: &SAMSequenceDictionary,
    ) -> HtsResult<Vec<SimpleInterval>> {
        if intervals.is_empty() {
            crate::shard::validateShardSize(self.readShardSize)?;
        }
        let mut shards = Vec::new();
        for interval in intervals {
            let mut division = crate::shard::divideIntervalIntoShards(
                interval, self.readShardSize, 0, dictionary,
            )?;
            while let Some(span) = division.nextInterval()? {
                shards.push(span);
            }
        }
        Ok(shards)
    }

    fn getAlignmentsFunction<T: LocusWalker>(
        &self,
        mut walker: T,
        source: &mut ReadsPathDataSource,
        reference: &mut ReferenceContext,
        shards: &[SimpleInterval],
        filters: &mut [Predicate<'_>],
    ) -> HtsResult<(T, bool)> {
        let dict = source.getHeader().getSequenceDictionary();
        let mut queries = shards
            .iter()
            .map(|shard| {
                QueryInterval::new(
                    dict.getSequenceIndex(shard.getContig()),
                    shard.getStart(),
                    shard.getEnd(),
                )
                .map_err(user)
            })
            .collect::<HtsResult<Vec<_>>>()?;
        // Adjacent shards in one partition share a BAM query, but each locus
        // is still assigned to exactly one shard, including at boundaries.
        let regions = QueryInterval::optimizeIntervals(&mut queries);
        source.setTraversalBounds(&regions, false)?;
        let seen = traverseShards(
            &mut walker,
            source,
            reference,
            shards,
            &regions,
            false,
            filters,
            self.shuffle,
            (!self.shuffle).then_some(self.readShardSize),
        )?;
        Ok((walker, seen))
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn mapPartitions<T: LocusWalker + Send>(
        &self,
        args: &ParsedArguments,
        path: &Path,
        source: &mut ReadsPathDataSource,
        reference: &mut ReferenceContext,
        shards: &[SimpleInterval],
        filters: &mut [Predicate<'_>],
        resolved: &ResolvedReadFilters,
        distributedCount: impl Fn() -> T + Sync,
    ) -> HtsResult<Vec<T>> {
        if shards.is_empty() {
            return Err(Failure(
                3,
                "java.lang.UnsupportedOperationException: empty collection".into(),
            ));
        }
        let n = self.workers.min(shards.len());
        let partition = |i: usize| &shards[i * shards.len() / n..(i + 1) * shards.len() / n];
        thread::scope(|scope| {
            let mut tasks = Vec::new();
            for i in 1..n {
                let batch = partition(i);
                let make = &distributedCount;
                tasks.push(
                    thread::Builder::new()
                        .spawn_scoped(scope, move || {
                            let mut local = Self::openReads(args, path)?;
                            let mut bases = ReferenceContext::new(path)?;
                            // Recreate only the worker's mutable predicates.
                            // The driver already resolved options and emitted warnings.
                            let mut predicates = resolved.predicates(args)?;
                            let result = self.getAlignmentsFunction(
                                make(),
                                &mut local,
                                &mut bases,
                                batch,
                                &mut predicates,
                            )?;
                            bases.close()?;
                            Ok::<_, Failure>(result)
                        })
                        .map_err(|e| Failure(3, e.to_string()))?,
                );
            }
            let mut out = Vec::with_capacity(n);
            out.push(self.getAlignmentsFunction(
                distributedCount(),
                source,
                reference,
                partition(0),
                filters,
            )?);
            for task in tasks {
                out.push(
                    task.join()
                        .map_err(|_| Failure(3, "Local Spark worker failed.".into()))??,
                );
            }
            if !out.iter().any(|(_, seen)| *seen) {
                self.checkEmptyReadExtents(args)?;
            }
            Ok(out.into_iter().map(|(tool, _)| tool).collect())
        })
    }
}
