//! Local execution of LocusWalkerSpark's unpadded, non-downsampled shards.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    locus_walker_native::{traverseShards, LocusWalker},
    read_walker_native::{Predicate, ReadsPathDataSource},
    reference_context_native::ReferenceContext,
    simple_interval::SimpleInterval,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::samtools::QueryInterval;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{path::Path, thread};

pub(crate) const FIELDS: &[Spec<'static>] = &[
    Spec::new("program-name", "", false, false),
    Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
    Spec::new("read-shard-size", "read-shard-size", false, false),
    Spec::new("shuffle", "shuffle", true, false),
];

pub(crate) struct LocusWalkerSpark {
    readShardSize: i32,
    shuffle: bool,
    workers: usize,
}

type ReadFilters = for<'a, 'b> fn(&'a ParsedArguments<'b>) -> HtsResult<Vec<Predicate<'a>>>;

impl LocusWalkerSpark {
    pub(crate) fn new(args: &ParsedArguments, readShardSize: i32) -> HtsResult<Self> {
        let workers = crate::gatk_spark_tool::localWorkers(args)?;
        Ok(Self {
            readShardSize,
            shuffle: args.get("shuffle") == Some("true"),
            workers,
        })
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

    // Each requested interval starts a new unpadded shard sequence.
    pub(crate) fn getAlignments(
        &self,
        intervals: &[SimpleInterval],
    ) -> HtsResult<Vec<SimpleInterval>> {
        if self.readShardSize < 1 {
            return Err(Failure(
                3,
                "java.lang.IllegalArgumentException: shardSize must be >= 1".into(),
            ));
        }
        let mut shards = Vec::new();
        for interval in intervals {
            let mut start = interval.getStart();
            loop {
                let end = start
                    .saturating_add(self.readShardSize - 1)
                    .min(interval.getEnd());
                shards.push(
                    SimpleInterval::new(Some(interval.getContig()), start, end).map_err(user)?,
                );
                if end == interval.getEnd() {
                    break;
                }
                start = end + 1;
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
        getDefaultReadFilters: ReadFilters,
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
                            let mut local = ReadsPathDataSource::new(args, Some(path))?;
                            if args.get("read-validation-stringency") == Some("STRICT") {
                                local.prepare_packed_bam_queries();
                            }
                            let mut bases = ReferenceContext::new(path)?;
                            let mut predicates = getDefaultReadFilters(args)?;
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
            if !self.shuffle && !out.iter().any(|(_, seen)| *seen) {
                // SparkSharder inserts unmatched intervals into the final
                // partition. An empty set of split points yields index -1.
                return Err(Failure(
                    3,
                    "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 1"
                        .into(),
                ));
            }
            Ok(out.into_iter().map(|(tool, _)| tool).collect())
        })
    }
}
