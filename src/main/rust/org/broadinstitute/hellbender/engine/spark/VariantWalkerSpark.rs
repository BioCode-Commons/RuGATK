//! Local traversal for Spark variant walkers.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    simple_interval::SimpleInterval,
    spark_sharder::{Groups, SparkSharder},
    variant_walker::native::user,
    variant_walker_context::VariantWalkerContext,
    variants_spark_source::VariantsSparkSource,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{reference::ReferenceSequenceFileFactory, SAMSequenceDictionary},
    tribble::index::{Index, IndexFactory},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFHeader, VCFReader},
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::collections::HashMap;

pub(crate) const ARGUMENTS: [Spec<'static>; 4] = [
    Spec::new("variantShardSize", "variantShardSize", false, false),
    Spec::new("shuffle", "shuffle", true, false),
    Spec::new("create-output-variant-index", "OVI", true, false),
    Spec::new(
        "add-output-vcf-command-line",
        "add-output-vcf-command-line",
        true,
        false,
    ),
];

pub(crate) struct VariantWalkerSpark {
    reader: VCFFileReader,
    header: VCFHeader,
    dictionary: SAMSequenceDictionary,
    intervals: Option<Vec<SimpleInterval>>,
    variantShardSize: i32,
    shuffle: bool,
    maxTaskFailures: i32,
    started: bool,
    drivingVariantFile: String,
    noPartitions: bool,
}

pub(crate) fn runPipeline(args: &ParsedArguments, maxTaskFailures: i32) -> HtsResult<()> {
    let shardSize = match args.get("variantShardSize") {
        None => 10000,
        Some(raw) => parseInt(&JStr::from_slice(&raw.encode_utf16().collect::<Vec<_>>())).map_err(|_|Failure(1,format!(
            "Argument variantShardSize has a bad value: {raw}. Failure constructing 'Integer' from the string '{raw}'.")))?,
    };
    if args.has("input") || args.has("read-index") || args.has("bam-partition-size") {
        return Err(Failure(
            69,
            "The local Spark variant walker does not load a BAM source.".into(),
        ));
    }
    let mut walker =
        VariantWalkerSpark::initializeVariants(args, shardSize, maxTaskFailures, None)?;
    let result = walker
        .computePartitionReadExtents()
        .and_then(|_| crate::print_variants_spark::processVariants(&mut walker, args));
    let closed = walker.reader.close().map_err(user);
    result.and(closed)
}

impl VariantWalkerSpark {
    fn initializeVariants(
        args: &ParsedArguments,
        variantShardSize: i32,
        maxTaskFailures: i32,
        readDictionary: Option<&SAMSequenceDictionary>,
    ) -> HtsResult<Self> {
        let drivingVariantFile = args.get("variant").ok_or("Missing variant input")?;
        let spec = args
            .get("reference")
            .map(HtsPath::new)
            .transpose()
            .map_err(user)?;
        let reference = spec
            .as_ref()
            .map(|spec| GATKSparkTool::initializeReference(spec).map(|(_, dictionary)| dictionary))
            .transpose()?;
        let (mut reader, header) = VariantsSparkSource::getHeader(drivingVariantFile)?;
        let dictionary = Self::getBestAvailableSequenceDictionary(
            &header,
            reference.or_else(|| readDictionary.cloned()),
        )?;
        let (intervals, unmapped) = GATKSparkTool::initializeIntervals(args, Some(&dictionary))?;
        if unmapped {
            return Err(Failure(
                69,
                "Unmapped Spark variant intervals are unavailable.".into(),
            ));
        }
        // VariantWalkerSpark.runTool broadcasts the local FASTA and
        // companion files. Even if initialization read a two-bit dictionary,
        // addReferenceFilesForSpark still asks HTSJDK for a FASTA suffix.
        if let Some(spec) = spec {
            ReferenceSequenceFileFactory::getDefaultDictionaryForReferenceSequence(
                spec.toPath().map_err(user)?,
            )
            .map_err(|error| Failure(3, error.toString()))?;
        }
        crate::shard::validateSparseIntervals(intervals.as_deref(), &dictionary, variantShardSize)?;
        if intervals.is_some() && !reader.isQueryable().map_err(user)? {
            let suffix = if drivingVariantFile.ends_with(".gz") {
                ".tbi"
            } else {
                ".idx"
            };
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {drivingVariantFile} at {drivingVariantFile}{suffix}")));
        }
        let shuffle = args.get("shuffle") == Some("true");
        Ok(Self {
            reader,
            header,
            dictionary,
            intervals,
            variantShardSize,
            shuffle,
            maxTaskFailures,
            started: false,
            drivingVariantFile: drivingVariantFile.to_owned(),
            noPartitions: false,
        })
    }

    // SparkSharder eagerly collects the first record per split before
    // the output format or path is validated. For a sites-only stream
    // the check can be folded into the regular traversal. With genotypes
    // the first actual split point is the serialization failure site.
    fn computePartitionReadExtents(&mut self) -> HtsResult<()> {
        if self.shuffle || self.header.getNGenotypeSamples() == 0 {
            return Ok(());
        }
        let first = if let Some(regions) = &self.intervals {
            let mut first = None;
            for region in regions {
                let mut rows = self
                    .reader
                    .query(region.getContig(), region.getStart(), region.getEnd())
                    .map_err(user)?;
                first = rows.next().transpose().map_err(user)?;
                if first.is_some() {
                    break;
                }
            }
            first
        } else {
            self.reader
                .iterator()
                .map_err(user)?
                .next()
                .transpose()
                .map_err(user)?
        };
        match first {
            Some(v) if v.hasGenotypes() => Err(Self::genotypeSerializationError(None)),
            Some(_) => Ok(()),
            None => Err(Self::emptySplitPoints(self.noInputPartitions()?)),
        }
    }

    // Disq's TribbleIndexIntervalFilteringTextInputFormat uses the
    // one-based bounds directly. Distinguish zero input splits from
    // splits that happen to contain no matching records. Only inspect
    // the index again when a traversal finds nothing.
    fn noInputPartitions(&self) -> HtsResult<bool> {
        let Some(regions) = &self.intervals else {
            return Ok(false);
        };
        let spec = HtsPath::new(&self.drivingVariantFile).map_err(user)?;
        let path = spec.toPath().map_err(user)?;
        let suffix = if self.drivingVariantFile.ends_with(".gz")
            || self.drivingVariantFile.ends_with(".bgz")
        {
            ".tbi"
        } else {
            ".idx"
        };
        let index =
            IndexFactory::loadIndex(&format!("{}{suffix}", path.display())).map_err(user)?;
        let mut empty = true;
        for r in regions {
            let blocks = index
                .getBlocks(r.getContig(), r.getStart(), r.getEnd())
                .map_err(|e| Failure(3, format!("java.lang.IllegalArgumentException: {e}")))?;
            empty &= blocks.is_empty();
        }
        Ok(empty)
    }

    pub(crate) fn noPartitions(&self) -> bool {
        self.noPartitions
    }

    // In GATK 4.7 Kryo reads genotypes into an HTSJDK LazyGenotypesContext
    // without its transient parser. Collecting the first variant per split
    // triggers this before the sink starts. With a shuffle it happens
    // during the write, after .parts exists.
    fn genotypeSerializationError(shuffleFailures: Option<i32>) -> Failure {
        let phase = if let Some(limit) = shuffleFailures {
            // The local variant walker has one map split and Groups::new()
            // creates one reduce partition. Map task 0 completes in stage 0.
            // The deterministic parser failure occurs on the reduce task.
            // Each additional attempt receives the next task ID.
            let attempt = (limit - 1).max(0);
            let taskId = 1 + attempt;
            format!(
                "Task 0 in stage 1.0 failed {limit} times, most recent failure: \
                 Lost task 0.{attempt} in stage 1.0 (TID {taskId}) (localhost executor driver)"
            )
        } else {
            "Exception while getting task result".to_owned()
        };
        Failure(
            3,
            format!(
                r#"org.apache.spark.SparkException: Job aborted due to stage failure: {phase}: com.esotericsoftware.kryo.KryoException: java.lang.NullPointerException: Cannot invoke "htsjdk.variant.variantcontext.LazyGenotypesContext$LazyParser.parse(Object)" because "this.parser" is null"#
            ),
        )
    }

    fn emptySplitPoints(noPartitions: bool) -> Failure {
        if noPartitions {
            return Failure(3, "java.lang.IllegalArgumentException: requirement failed: Number of partitions (0) must be positive.".into());
        }
        Failure(
            3,
            "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 1".into(),
        )
    }

    pub(crate) fn started(&self) -> bool {
        self.started
    }

    fn getBestAvailableSequenceDictionary(
        header: &VCFHeader,
        reference: Option<SAMSequenceDictionary>,
    ) -> HtsResult<SAMSequenceDictionary> {
        let fromVCF = header.getSequenceDictionary().map_err(user)?;
        if fromVCF.as_ref().is_some_and(|dict| {
            dict.getSequences()
                .iter()
                .all(|s| s.getSequenceLength() == 0)
        }) {
            if let Some(reference) = reference {
                return Ok(reference);
            }
        }
        fromVCF
            .or(reference)
            .ok_or_else(|| Failure(69, "Missing variant sequence dictionary.".into()))
    }

    pub(crate) fn getHeaderForVariants(&self) -> &VCFHeader {
        &self.header
    }

    pub(crate) fn getVariants(
        &mut self,
        mut emit: impl FnMut(VariantWalkerContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let mut ranges = HashMap::<&str, Vec<(i32, i32)>>::new();
        let mut windows: Vec<(&str, i32, i32)> = Vec::new();
        for interval in self.intervals.as_deref().unwrap_or_default() {
            ranges
                .entry(interval.getContig())
                .or_default()
                .push((interval.getStart(), interval.getEnd()));
            // Share a seek for nearby intervals (the Tabix linear index
            // has 16 KiB windows). Always reapply exact bounds below.
            if let Some(last) = windows.last_mut() {
                if last.0 == interval.getContig()
                    && interval.getStart() <= last.2.saturating_add(1 << 14)
                {
                    last.2 = last.2.max(interval.getEnd());
                    continue;
                }
            }
            windows.push((interval.getContig(), interval.getStart(), interval.getEnd()));
        }
        let sharder = self.shuffle.then(|| {
            SparkSharder::new(
                self.intervals.as_deref(),
                &self.dictionary,
                self.variantShardSize,
            )
        });
        let mut groups = self.shuffle.then(Groups::new);
        let mut buffered = HashMap::<SimpleInterval, Vec<VariantContext>>::new();
        // Disq's bounded input tests overlap. The subsequent per-shard
        // filter retains only records whose start lies inside the shard.
        let mut visit = |variant: VariantContext| -> HtsResult<()> {
            let contig = variant.getContig();
            let (start, end) = (variant.getStart(), variant.getEnd());
            let startsInside = if self.intervals.is_some() {
                let Some(regions) = ranges.get(contig) else {
                    return Ok(());
                };
                let Some(&(from, _)) =
                    regions.get(regions.partition_point(|&(_, last)| last < start))
                else {
                    return Ok(());
                };
                if from > end {
                    return Ok(());
                }
                from <= start
            } else {
                true
            };
            if variant.hasGenotypes() {
                self.started = self.shuffle;
                return Err(Self::genotypeSerializationError(
                    self.shuffle.then_some(self.maxTaskFailures),
                ));
            }
            self.started = true;
            if let (Some(map), Some(groups)) = (&sharder, &mut groups) {
                map.groupByLocatable(groups, contig, start, end)?;
                if startsInside {
                    buffered
                        .entry(map.interval(contig, start)?)
                        .or_default()
                        .push(variant);
                }
            } else {
                let length = end.wrapping_sub(start).wrapping_add(1);
                if length > self.variantShardSize {
                    return Err(Failure(3,format!("org.broadinstitute.hellbender.exceptions.UserException: Max size of locatable exceeded. Max size is {}, but locatable size is {length}. Try increasing shard size and/or padding. Locatable: {}",
                        self.variantShardSize,variant.toString().map_err(user)?)));
                }
                if startsInside {
                    emit(VariantWalkerContext::new(variant))?;
                }
            }
            Ok(())
        };
        if self.intervals.is_none() {
            for row in self.reader.iterator().map_err(user)? {
                visit(row.map_err(user)?)?;
            }
        } else {
            let mut previous = None;
            for (contig, start, end) in windows {
                for row in self.reader.query(contig, start, end).map_err(user)? {
                    let variant = row.map_err(user)?;
                    // A deletion can span two disjoint query windows.
                    if previous.is_some_and(|(c, last)| c == contig && variant.getStart() <= last) {
                        continue;
                    }
                    visit(variant)?;
                }
                previous = Some((contig, end));
            }
        }
        if !self.started {
            self.noPartitions = self.noInputPartitions()?;
            if !self.shuffle {
                return Err(Self::emptySplitPoints(self.noPartitions));
            }
        }
        if let Some(groups) = groups {
            for boundary in groups.boundaries() {
                let variants = buffered.remove(boundary.getInterval()).unwrap_or_default();
                for variant in boundary.createShard(variants) {
                    emit(VariantWalkerContext::new(variant))?;
                }
            }
            if !buffered.is_empty() {
                return Err(Failure(3, "Unassigned variant shard.".into()));
            }
        }
        Ok(())
    }
}

#[cfg(feature = "preview-file-tools")]
#[path = "../../tools/examples/ExampleVariantWalkerSpark.rs"]
pub(crate) mod example;
