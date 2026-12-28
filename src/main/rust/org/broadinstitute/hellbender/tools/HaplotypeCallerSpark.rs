//! Native HaplotypeCallerSpark for ordered BAM splits and the ReadsPipelineSpark handoff.
//! The Spark fast path uses independent activity bands per shard. Strict mode joins
//! states by contig before filling assembly regions from the original read stream.
#![allow(non_snake_case)]
use crate::{
    activity_profile_state_range::ActivityProfileStateRange,
    assembly_region::AssemblyRegionWithReads,
    failure::{Failure, HtsResult},
    find_assembly_regions_spark::{
        getActivityProfileStatesFromReads, getAssemblyRegionsFastFromReads,
        getReadlessAssemblyRegionsByContig, getReadlessAssemblyRegionsFunction, partitionReads,
        toAssemblyRegionFromReads,
    },
    haplotype_caller_native::{call_region, caller_arguments, native_features::CallerOverlaps, CallerConfiguration},
    haplotype_caller_engine_native::{
        self as hc, HaplotypeCallerActivityEvaluator, HeaderArguments,
    },
    non_checksum_local_file_system::OutputPermissions,
    pairhmm_likelihood_calculation_engine_native::PairHMMLikelihoodCalculationEngine,
    queryname_sam::sam_error,
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    assembly_region_read_shard_argument_collection::AssemblyRegionReadShardArgumentCollection,
    readless_assembly_region::ReadlessAssemblyRegion,
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_confidence_model::native::RefVsAnyModel,
    reference_context_native::ReferenceContext,
    shard_boundary::ShardBoundary,
    simple_interval::SimpleInterval,
    spark_sharder::{AssemblyLayout, AssemblyTask, ShuffledReadShards, SparkSharder},
    utils::newRandomGenerator,
};
use ruhtsjdk::htsjdk::{samtools::{SAMFileHeader, SAMRecord, SAMSequenceDictionary}, variant::vcf::VCFHeader};
use rupicard_jdk::java::util::random::Random;
use std::{cell::RefCell, sync::Arc};

#[path = "HaplotypeCallerSpark/cli.rs"]
mod cli;
#[cfg(all(feature = "gkl-bgzf", feature = "bwa-index", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
pub(crate) use cli::{CallerSettings, Contamination};
#[cfg(all(feature = "gkl-bgzf", feature = "bwa-index", not(feature = "htsjdk-jni"), target_os = "linux", target_arch = "x86_64"))]
pub(crate) use caller_arguments::CONTAMINATION_ARGUMENTS;
pub(crate) use caller_arguments::HaplotypeCallerArgumentCollection;

use crate::{
    gvcf_block_combiner_native::GVCFBlockCombiner,
    variants_spark_sink::{VariantSource, VariantsSparkSink},
};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;

/// The inputs to callVariantsWithHaplotypeCallerAndWriteOutput for the
/// standalone caller and the optional BWA pipeline. The caller consumes
/// the same ordered reads without building a second alignment index.
pub struct HaplotypeCallerSparkInput {
    pub filteredReadsForHC: Vec<SAMRecord>,
    pub readsHeader: Arc<SAMFileHeader>,
    pub sequenceDictionary: SAMSequenceDictionary,
    pub reference: String,
    pub intervalShards: Vec<ShardBoundary>,
    pub shardingArgs: AssemblyRegionReadShardArgumentCollection,
    pub assemblyRegionArgs: AssemblyRegionArgumentCollection,
    pub(crate) hcArgs: HaplotypeCallerArgumentCollection,
    pub output: String,
    pub annotations: Vec<&'static str>,
    pub(crate) overlapHeaders: Option<Box<CallerOverlaps<()>>>,
    // None disables the panel. Some(0) still requests posteriors, using
    // flat priors at every site in the empty Spark feature context.
    pub(crate) populationPriors: Option<i32>,
    pub strict: bool,
    pub createOutputVariantIndex: bool,
    pub(crate) outputPermissions: Option<OutputPermissions>,
    pub emitReferenceConfidence: String,
}

pub const DEFAULT_READSHARD_SIZE: i32 = 5000;

struct PendingAssembly<'a> {
    index: i32,
    reads: &'a [SAMRecord],
    following: usize,
    spans: Vec<ReadlessAssemblyRegion>,
    cap: i32,
    maxLength: Option<i32>,
}

struct StrictPlan<'a> {
    ranges: Vec<PendingAssembly<'a>>,
    random: Random,
}

impl StrictPlan<'_> {
    fn applySecondJoin(&mut self, first: &AssemblyTask, second: &AssemblyTask) -> HtsResult<()> {
        let count = self.ranges.iter().map(|group| group.spans.len()).sum::<usize>();
        if second.shards.len() != count {
            return Err(Failure(69, "Strict assembly changes the Spark task layout".into()));
        }
        if second.sameInput(first) {
            return Ok(());
        }
        // The assembly padding can be shorter than the discovery padding.
        // If only trailing input partitions drop out, every retained record
        // has passed the first length check. Removing a suffix cannot create
        // another coordinate with more reads than the downsampling cap.
        if second.owner != first.owner || second.reads.start != first.reads.start
            || second.reads.end > first.reads.end
        {
            return Err(Failure(69, "Strict assembly changes the Spark task layout".into()));
        }
        let removed = first.reads.end - second.reads.end;
        for group in &mut self.ranges {
            // Each slice is relative to the original coalesced read input.
            // Account for later contigs that do not belong to a target too.
            let original = group.reads;
            let keep = original.len().saturating_sub(removed.saturating_sub(group.following));
            group.reads = &original[..keep];
            group.following = group.following.saturating_sub(removed);
        }
        Ok(())
    }
}

// Indexed local FASTA readers support independent random seeks. Keep one
// for discovery and one for calling, since activity iteration can be paused
// inside a call. Each still starts with an empty cache in every task.
#[derive(Default)]
struct TaskReference {
    reader: Option<ReferenceContext>,
    reuse: bool,
}

impl TaskReference {
    // The evaluator broadcast opens the indexed reference on the driver
    // before sharding. Reuse the untouched reader in the first calling task.
    fn initial(reference: &str) -> HtsResult<Self> {
        Ok(Self { reader: Some(ReferenceContext::new(reference)?), reuse: false })
    }

    fn open(&mut self, tool: &HaplotypeCallerSpark<'_>) -> HtsResult<&mut ReferenceContext> {
        Ok(match &mut self.reader {
            Some(reader) => reader,
            empty => empty.insert(tool.taskReferenceSequenceFile()?),
        })
    }

    fn finish(&mut self) -> HtsResult<()> {
        if self.reuse {
            if let Some(reader) = &mut self.reader {
                reader.resetWindow();
            }
        } else if let Some(reader) = self.reader.take() {
            reader.close()?;
        }
        Ok(())
    }
}

impl Drop for TaskReference {
    fn drop(&mut self) {
        // A failed task or sink can stop the traversal before the final
        // partition. Preserve that error if cleanup also fails.
        if let Some(reader) = self.reader.take() {
            let _ = reader.close();
        }
    }
}

#[derive(Default)]
struct TaskResources<'a> {
    setup: Option<call_region::CallerSetup<'a>>,
    firstPairHMM: Option<PairHMMLikelihoodCalculationEngine>,
    discovery: TaskReference,
    calling: TaskReference,
}

pub struct HaplotypeCallerSpark<'a> {
    input: &'a HaplotypeCallerSparkInput,
    configuration: CallerConfiguration<'a>,
    unwrapUserException: bool,
    shuffle: bool,
}

impl<'a> HaplotypeCallerSpark<'a> {
    /// ReadsPipelineSpark calls the static HC entry point. It supplies the
    /// same HC, sharding and assembly options as the standalone driver.
    pub fn new(input: &'a HaplotypeCallerSparkInput) -> HtsResult<Self> {
        Self::withArguments(input, false, false, 1, None)
    }

    fn withArguments(
        input: &'a HaplotypeCallerSparkInput,
        unwrapUserException: bool,
        shuffle: bool,
        partitions: usize,
        contamination: Option<cli::Contamination>,
    ) -> HtsResult<Self> {
        // ReadsPipelineSpark constructs the overlap annotator when creating
        // the evaluator broadcast, after BQSR output and before sharding.
        if let Some(headers) = &input.overlapHeaders {
            headers.initializeOverlapAnnotator()?;
        }
        // SparkSharder eagerly collects the first read of each partition.
        // Shuffling bypasses the initial ordered join. In strict shuffle
        // mode the later ordered join has no regions if there were no reads.
        if !shuffle || input.strict {
            let dictionary = if shuffle {
                input.readsHeader.getSequenceDictionary()
            } else {
                &input.sequenceDictionary
            };
            SparkSharder::validateFirstSplitPoint(
                &input.filteredReadsForHC, dictionary, !shuffle && !input.intervalShards.is_empty(), partitions,
            )?;
        }
        let wrapTaskErrors = input.strict && !unwrapUserException;
        let unsupported = |name: &str| Failure(69, format!("Unsupported Spark HC annotation {name}"));
        let configuration = match contamination {
            Some(options) => CallerConfiguration::newWithContamination(
                &input.readsHeader, &input.assemblyRegionArgs, &input.hcArgs,
                &input.emitReferenceConfidence, &input.annotations, wrapTaskErrors,
                options.fraction, options.file.as_deref(), unsupported,
            )?,
            None => CallerConfiguration::new(
                &input.readsHeader, &input.assemblyRegionArgs, &input.hcArgs,
                &input.emitReferenceConfidence, &input.annotations, wrapTaskErrors, unsupported,
            )?,
        };
        Ok(Self { input, configuration, unwrapUserException, shuffle })
    }

    pub fn useVariantAnnotations(&self) -> bool { true }

    pub fn getDefaultReadFilters(&self) -> &'static [&'static str] {
        hc::makeStandardHCReadFilters()
    }

    pub fn getDefaultVariantAnnotationGroups() -> &'static [&'static str] {
        hc::getStandardHaplotypeCallerAnnotationGroups()
    }

    pub(crate) fn makeVariantAnnotations(
        args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments,
        referenceConfidence: bool,
    ) -> HtsResult<Vec<&'static str>> {
        crate::haplotype_caller_native::makeVariantAnnotations(args, referenceConfidence)
    }

    pub fn callVariantsWithHaplotypeCallerAndWriteOutput(
        input: &'a HaplotypeCallerSparkInput,
    ) -> HtsResult<()> {
        Self::callPipeline(input, None, false)
    }

    /// The marked reads were gathered by a single coordinate-sort reducer.
    /// Even a split input therefore has just one caller task and RNG stream.
    pub(crate) fn callPipeline(
        input: &'a HaplotypeCallerSparkInput, contamination: Option<cli::Contamination>,
        useJdkDeflater: bool,
    ) -> HtsResult<()> {
        let calling = TaskReference::initial(&input.reference)?;
        Self::withArguments(input, false, false, 1, contamination)?
            .processAssemblyRegions(None, AssemblyLayout::default(), calling, useJdkDeflater)
    }

    fn strictPlan(
        &self, task: Option<&AssemblyTask>, discovery: &mut TaskReference,
    ) -> HtsResult<StrictPlan<'a>> {
        let random = RefCell::new(newRandomGenerator());
        let ranges = self.discover(task, &random, discovery, |_| {
            Err(Failure(3, "Unexpected filled region during strict discovery".into()))
        })?;
        Ok(StrictPlan { ranges, random: random.into_inner() })
    }

    fn rejectBCF(output: &str) -> HtsResult<()> {
        use crate::variant_walker::native::user;
        if output.ends_with(".bcf") || output.ends_with(".bcf.gz") {
            return Err(user("It is currently not possible to write a BCF file on spark.  See https://github.com/broadinstitute/gatk/issues/4303 for more details ."));
        }
        Ok(())
    }

    fn processAssemblyRegions(
        &self, mask: Option<&str>, layout: AssemblyLayout, calling: TaskReference,
        useJdkDeflater: bool,
    ) -> HtsResult<()> {
        // GATK constructs an evaluator in the strict discovery pass and
        // a driver engine before opening the sink in either mode. Validate
        // assembly and likelihood settings here, before creating .parts.
        // No reference bases are fetched and no task iterator or RNG is advanced here.
        let setup = call_region::CallerSetup::new(&self.configuration)?;
        // The static ReadsPipelineSpark entry does not unwrap a hardware
        // UserException raised by an evaluator inside a strict Spark task.
        let firstPairHMM = setup.createLikelihoodCalculationEngine(
            &self.configuration, None, self.input.strict && !self.unwrapUserException,
        )?;
        // The second SparkSharder collects interval partition indexes
        // eagerly. All strict discovery errors precede creation of the
        // output, even though filling each region still happens lazily.
        let AssemblyLayout { tasks, strictPoints, randomOwner } = layout;
        let mut strict = Vec::new();
        if self.input.strict {
            let mut discovery = TaskReference::default();
            if let Some(points) = strictPoints {
                for (i, task) in tasks.iter().enumerate() {
                    discovery.reuse = i + 1 < tasks.len() && self.canReuseReference();
                    strict.push(self.strictPlan(Some(task), &mut discovery)?);
                }
                // The new regions have their own padding. Compute the
                // second join on those intervals and the reads dictionary.
                // Pair the groups only if the new join preserves each
                // group's ownership and keeps a prefix of its read input.
                let spans = strict.iter()
                    .flat_map(|plan| plan.ranges.iter())
                    .flat_map(|group| group.spans.iter())
                    .map(|region| region.getPaddedSpan());
                let joined = points.assign(self.input.readsHeader.getSequenceDictionary(), spans)?;
                if joined.len() != tasks.len() {
                    return Err(Failure(69, "Strict assembly changes the Spark task layout".into()));
                }
                for ((first, second), plan) in tasks.iter().zip(&joined).zip(&mut strict) {
                    plan.applySecondJoin(first, second)?;
                }
            } else {
                strict.push(self.strictPlan(None, &mut discovery)?);
            }
        }
        let mut header = self.makeVCFHeader()?;
        // Standalone HC dereferences output in runTool. ReadsPipelineSpark
        // first needs it in VariantsSparkSink, after making the HC header.
        if !self.unwrapUserException && self.input.output == "null" {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Null object is not allowed here.".into()));
        }
        // BucketUtils.makeFilePathAbsolute applies File normalization to
        // local names before Disq inspects the extension. HtsPath resolves
        // the path itself; only its trailing separator affects the suffix.
        let raw = self.input.output.as_str();
        let output = if raw.ends_with('/') && !raw.starts_with("file:")
            && !["gs://", "hdfs://", "http://", "https://"].iter().any(|prefix| raw.starts_with(*prefix))
        {
            match raw.trim_end_matches('/') {
                "" => "/",
                path => path,
            }
        } else {
            raw
        };
        let blocks = if self.configuration.args.emitReferenceConfidence == ReferenceConfidenceMode::GVCF {
            // The sink rejects BCF before constructing the block combiner,
            // even if a trailing slash bypassed runTool's first check.
            Self::rejectBCF(output)?;
            let defaults;
            let gq = match self.configuration.hcArgs.GVCFGQBands.as_deref() {
                Some(bands) => bands,
                None => {
                    defaults = (1..=60).chain([70, 80, 90, 99]).collect::<Vec<_>>();
                    &defaults
                }
            };
            // Spark validates floor-blocks in HC but both its header and its
            // block iterator use GVCFBlockCombiner(gqPartitions, false).
            let combiner = GVCFBlockCombiner::new(gq, false)?;
            combiner.addRangesToHeader(&mut header)?;
            Some(combiner)
        } else {
            None
        };
        let mut source = Partition {
            tool: self,
            resources: TaskResources {
                setup: Some(setup), firstPairHMM: Some(firstPairHMM),
                discovery: TaskReference::default(), calling,
            },
            strict: strict.into_iter(), blocks, started: false,
            multiple: tasks.len() > 1, randomOwner, tasks: tasks.into_iter(),
        };
        let writeIndex = self.input.createOutputVariantIndex;
        match self.input.outputPermissions {
            // ReadsPipelineSpark already resolved its output permissions
            // for both sinks. Use the same compression choice for each.
            Some(permissions) => VariantsSparkSink::writeVariantsWithDeflater(
                output, &mut source, &header, writeIndex, useJdkDeflater, || Ok(permissions),
            ),
            None => VariantsSparkSink::writeVariants(
                output, &mut source, &header, writeIndex, mask, useJdkDeflater,
            ),
        }
    }

    /// mapPartitions reuses the genotyper, annotation state and HMM
    /// workspace until the last assembly region in this partition.
    pub fn assemblyFunction(
        &self, emit: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.assemblyTask(None, false, &mut None, None, &mut TaskResources::default(), emit)
    }

    fn assemblyTask(
        &self, task: Option<&AssemblyTask>, multiple: bool,
        randomOwner: &mut Option<usize>, strict: Option<StrictPlan<'_>>,
        resources: &mut TaskResources<'a>,
        mut emit: impl FnMut(VariantContext) -> HtsResult<()>,
    ) -> HtsResult<()> {
        // Direct assemblyFunction callers have no driver setup. For a
        // normal Spark job consume the unused driver HMM once. Subsequent
        // partitions still start with fresh likelihood state and caches.
        let setup = match &mut resources.setup {
            Some(setup) => setup,
            empty => empty.insert(call_region::CallerSetup::new(&self.configuration)?),
        };
        let mut caller = match resources.firstPairHMM.take() {
            Some(engine) => call_region::PartitionCaller::withPairHMM(
                &self.configuration, setup, engine, || resources.calling.open(self),
            )?,
            None => call_region::PartitionCaller::new(
                &self.configuration, setup, || resources.calling.open(self),
            )?,
        };
        let (ready, random) = match strict {
            Some(plan) => (Some(plan.ranges), plan.random),
            None => (None, newRandomGenerator()),
        };
        // Utils.getRandomGenerator is shared by tasks in a local JVM.
        // A sole consumer sees its own draws in order irrespective of
        // scheduling. Stop as soon as a different task also needs the RNG.
        let mut check = if multiple {
            let owner = task.ok_or("Missing assembly task")?.owner;
            (*randomOwner != Some(owner)).then_some(owner)
        } else {
            None
        };
        let random = RefCell::new(random);
        let calls = self.traverse(task, ready, &random, &mut resources.discovery, |region| {
            let calls = if let Some(owner) = check {
                let mut generator = random.borrow_mut();
                let mut checked = CheckedGaussian { inner: &mut *generator, used: false };
                let calls = caller.callRegion(region, &mut checked, self.input.populationPriors)?;
                if checked.used {
                    if randomOwner.is_some() {
                        return Err(Failure(69, "Shared random draws across Spark tasks".into()));
                    }
                    *randomOwner = Some(owner);
                    check = None;
                }
                calls
            } else {
                caller.callRegion(region, &mut *random.borrow_mut(), self.input.populationPriors)?
            };
            for call in calls {
                emit(call)?;
            }
            Ok(())
        });
        drop(caller);
        calls.and(resources.calling.finish())
    }

    fn canReuseReference(&self) -> bool {
        // BGZF readers have additional state beneath ReferenceContext.
        // Leave their per-task open/close behaviour unchanged.
        let path = &self.input.reference;
        path.ends_with(".fa") || path.ends_with(".fasta") || path.ends_with(".fna")
    }

    fn taskReferenceSequenceFile(&self) -> HtsResult<ReferenceContext> {
        ReferenceContext::new(&self.input.reference)
    }

    pub fn makeVCFHeader(&self) -> HtsResult<VCFHeader> {
        let hcArgs = HeaderArguments {
            annotateDiscovered: self.configuration.hcArgs.annotateDiscovered,
            // --gam USE_POSTERIOR_PROBABILITIES adds GP and PG via the
            // assignment method below. It does not enable support-variant
            // annotations or request a PP field on reference blocks.
            supportVariants: self.input.populationPriors.is_some(),
            doNotRunPhysicalPhasing: self.configuration.args.doNotRunPhysicalPhasing,
            flowAssemblyCollapseHKerSize: 0,
            filterAlleles: false,
            emitReferenceConfidence: self.configuration.args.emitReferenceConfidence(),
            dragstrParams: false,
            genotypeAssignmentMethod: self.configuration.hcArgs.genotypeAssignmentMethod,
        };
        let mut descriptions = self.configuration.annotationPlan.descriptions(hcArgs.emitReferenceConfidence)?;
        if let Some(headers) = &self.input.overlapHeaders {
            headers.getOverlapNames(&mut descriptions)?;
        }
        hc::makeVCFHeader(
            self.input.readsHeader.getSequenceDictionary(),
            &self.configuration.samples,
            Vec::new(),
            descriptions,
            &hcArgs,
        )
    }

    /// A single Spark partition owns one evaluator. Keep its state and the
    /// positional downsampler's random stream alive across all of its shards.
    pub fn getAssemblyRegions(
        &self,
        consume: impl FnMut(AssemblyRegionWithReads<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        self.traverse(None, None, &RefCell::new(newRandomGenerator()), &mut TaskReference::default(), consume)
    }

    fn traverse(
        &self,
        task: Option<&AssemblyTask>,
        ready: Option<Vec<PendingAssembly<'_>>>,
        random: &RefCell<Random>,
        discovery: &mut TaskReference,
        mut consume: impl FnMut(AssemblyRegionWithReads<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let pending = match ready {
            Some(pending) => pending,
            None => self.discover(task, random, discovery, &mut consume)?,
        };
        // The second downsampler draws from the same RNG. It may not
        // advance until every first-pass range has been consumed.
        if !self.input.strict { return Ok(()); }
        let mut unexamined = self.input.filteredReadsForHC.as_slice();
        let mut joined = false;
        for group in pending {
            joined |= !group.spans.is_empty();
            self.fill(group, &mut unexamined, random, &mut consume)?;
        }
        if self.shuffle && joined {
            ReadPartition::validateLengths(
                unexamined, self.input.shardingArgs.readShardSize, self.unwrapUserException, false, None,
            )?;
        }
        Ok(())
    }

    fn discover(
        &self,
        task: Option<&AssemblyTask>,
        random: &RefCell<Random>,
        discovery: &mut TaskReference,
        mut consume: impl FnMut(AssemblyRegionWithReads<'_>) -> HtsResult<()>,
    ) -> HtsResult<Vec<PendingAssembly<'a>>> {
        let input = self.input;
        let header = &input.readsHeader;
        let mut genotypers = self.configuration.activeGenotypers()?;
        let mut refModel = RefVsAnyModel::new(self.configuration.hcArgs.refModelDelQual, false);
        let mut warn = |s: &str| eprintln!("{s}");
        let mut evaluator = self.configuration.evaluator(&mut genotypers, &mut refModel, &mut warn);
        let reference = discovery.open(self)?;
        let (mut unexamined, mut shards) = match task {
            Some(task) => (
                &input.filteredReadsForHC[task.reads.clone()],
                &input.intervalShards[task.shards.clone()],
            ),
            None => (input.filteredReadsForHC.as_slice(), input.intervalShards.as_slice()),
        };
        let hasShards = !shards.is_empty();
        let mut part = ReadPartition::new(unexamined);
        let mut shuffled = self.shuffle.then(ShuffledReadShards::new);
        let limit = input.shardingArgs.readShardSize;
        let mut pending = Vec::new();
        let cap = input.assemblyRegionArgs.maxReadsPerAlignmentStart;
        let mut starts = OrderedStarts::new(header, cap);
        while let Some(first) = shards.first() {
            let contig = first.getContig();
            let n = shards.iter().take_while(|s| s.getContig() == contig).count();
            let (sameContig, rest) = shards.split_at(n);
            shards = rest;
            let index = header.getSequenceDictionary().getSequenceIndex(contig);
            let reads = part.takeContig(contig, index)?;
            if let Some(groups) = &mut shuffled {
                // Spark's groupByKey path has no maxLocatableLength
                // check and does not produce unused padded intervals.
                groups.addContig(sameContig, reads)?;
                if input.strict && !reads.is_empty() {
                    pending.push(PendingAssembly {
                        index, reads, following: part.remaining.len(), spans: Vec::new(), cap,
                        maxLength: None,
                    });
                }
                continue;
            }
            let following = part.remaining.len();
            let mut source = ReadPartition::new(reads);
            if input.strict {
                let states = sameContig.iter().map(|shard| {
                    let candidates = source.locatablesPerShard(
                        shard.getPaddedSpan(), limit, self.unwrapUserException, &mut unexamined,
                        following, Some(&mut starts),
                    )?;
                    self.activityStates(shard, candidates, starts.cap(), &mut *reference, &mut evaluator, random)
                });
                let spans = self.strictRegions(states)?;
                pending.push(PendingAssembly {
                    index, reads, following, spans, cap, maxLength: None,
                });
            } else {
                for shard in sameContig {
                    let padded = shard.getPaddedSpan();
                    let candidates = source.locatablesPerShard(
                        padded, limit, self.unwrapUserException, &mut unexamined,
                        following, Some(&mut starts),
                    )?;
                    self.consumeFast(
                        shard, candidates, starts.cap(), &mut *reference, &mut evaluator, random, &mut consume,
                    )?;
                }
            }
        }
        if let Some(groups) = shuffled {
            if input.strict {
                // Draw all first-pass samples in shuffled order. A given
                // contig's ranges may be interrupted by unrelated contigs.
                let states = groups.shards().map(|item| {
                    let (shard, candidates) = item?;
                    self.activityStates(&shard, candidates, cap, &mut *reference, &mut evaluator, random)
                });
                let mut grouped = getReadlessAssemblyRegionsByContig(
                    states, header, &input.assemblyRegionArgs,
                )?;
                // The second SparkSharder join is never shuffled. It sorts
                // padded boundaries using IntervalUtils.compareLocatables.
                for group in &mut pending {
                    let Some(boundaries) = grouped.remove(&group.index) else { continue; };
                    let spans = &mut group.spans;
                    *spans = boundaries;
                    spans.sort_by_key(|r| (r.getPaddedSpan().getStart(), r.getPaddedSpan().getEnd()));
                    // Equal boundaries with identical activity are interchangeable.
                    // Keep all of them. Differing regions require the exact order
                    // of the intermediate Spark repartition for equal sort keys.
                    if spans.windows(2).any(|p| {
                        p[0].getPaddedSpan() == p[1].getPaddedSpan() && p[0] != p[1]
                    }) {
                        return Err(Failure(69, "Ambiguous padded assembly-region order after shuffling".into()));
                    }
                }
                if !grouped.is_empty() {
                    return Err(Failure(69, "Unmatched contig in shuffled assembly regions".into()));
                }
            } else {
                for item in groups.shards() {
                    let (shard, candidates) = item?;
                    self.consumeFast(&shard, candidates, cap, &mut *reference, &mut evaluator, random, &mut consume)?;
                }
            }
        }
        // AbstractIterator.computeNext consumes the remaining records
        // after releasing the last shard, unless there were no shards at all.
        if !self.shuffle && hasShards {
            ReadPartition::validateLengths(
                unexamined, limit, self.unwrapUserException, false, input.strict.then_some(&mut starts),
            )?;
            // Assembly padding can exceed discovery padding. Only bypass
            // the second sampler after checking the entire coalesced input.
            if input.strict && cap > 0 && starts.cap() == 0 {
                for group in &mut pending {
                    group.cap = 0;
                    group.maxLength = Some(starts.maxLength);
                }
            }
        }
        discovery.finish()?;
        Ok(pending)
    }

    /// Run the per-contig band pass directly over the ordered ranges.
    /// Only the current shard retains its three per-locus arrays. The
    /// filter has no random draws, so discovery order remains unchanged.
    fn strictRegions(
        &self,
        mut ranges: impl Iterator<Item = HtsResult<ActivityProfileStateRange>>,
    ) -> HtsResult<Vec<ReadlessAssemblyRegion>> {
        let Some(first) = ranges.next().transpose()? else { return Ok(Vec::new()); };
        let mut discoveryError = None;
        let filtered = {
            let successful = ranges.by_ref().map_while(|range| match range {
                Ok(value) => Some(value),
                Err(error) => { discoveryError = Some(error); None }
            }).fuse();
            let ordered = std::iter::once(first).chain(successful);
            getReadlessAssemblyRegionsFunction(
                ordered, self.input.readsHeader.clone(), &self.input.assemblyRegionArgs,
            ).and_then(|regions| regions.collect::<HtsResult<Vec<_>>>())
        };
        if let Some(error) = discoveryError {
            return Err(error);
        }
        if filtered.is_err() {
            // The original groupByKey first finishes activity discovery.
            // A later discovery error takes priority over filter failure.
            for range in ranges { range?; }
        }
        filtered
    }

    fn activityStates(
        &self,
        shard: &ShardBoundary,
        candidates: &[SAMRecord],
        cap: i32,
        reference: &mut ReferenceContext,
        evaluator: &mut HaplotypeCallerActivityEvaluator<'_>,
        random: &RefCell<Random>,
    ) -> HtsResult<ActivityProfileStateRange> {
        let header = &self.input.readsHeader;
        let start = shard.getPaddedSpan().getStart();
        let reads = partitionReads(candidates, start, header, cap, random)?;
        getActivityProfileStatesFromReads(
            shard.getInterval(), reads, header, Some(reference), None, evaluator,
        )
    }

    fn consumeFast(
        &self,
        shard: &ShardBoundary,
        candidates: &[SAMRecord],
        cap: i32,
        reference: &mut ReferenceContext,
        evaluator: &mut HaplotypeCallerActivityEvaluator<'_>,
        random: &RefCell<Random>,
        consume: &mut impl FnMut(AssemblyRegionWithReads<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let header = &self.input.readsHeader;
        let assembly = &self.input.assemblyRegionArgs;
        let reads = partitionReads(
            candidates, shard.getPaddedSpan().getStart(), header, cap, random,
        )?;
        let regions = getAssemblyRegionsFastFromReads(
            shard, reads, header, Some(reference), None, evaluator, assembly, false,
        )?;
        for region in regions {
            consume(region?)?;
        }
        Ok(())
    }

    fn fill<'r>(
        &self,
        group: PendingAssembly<'r>,
        unexamined: &mut &'r [SAMRecord],
        random: &RefCell<Random>,
        consume: &mut impl FnMut(AssemblyRegionWithReads<'_>) -> HtsResult<()>,
    ) -> HtsResult<()> {
        let header = &self.input.readsHeader;
        let PendingAssembly { reads, following, spans, cap, maxLength, .. } = group;
        let mut source = ReadPartition::new(reads);
        let mut previous = 0;
        for boundary in spans {
            let padded = boundary.getPaddedSpan();
            // Only the ordinary discovery path checked the same read length
            // limit already. The shuffled path first checks it at this join.
            let candidates = if self.shuffle {
                source.locatablesPerShard(
                    padded, self.input.shardingArgs.readShardSize,
                    self.unwrapUserException, unexamined, following, None,
                )?
            } else {
                let through = if maxLength.is_some() {
                    source.throughFrom(padded.getEnd(), previous)
                } else {
                    source.through(padded.getEnd())
                };
                let candidates = source.overlapPrefix(padded.getStart(), through, maxLength)?;
                // overlapPrefix has already removed the expired prefix.
                // The first unseen record is just after this returned slice.
                previous = candidates.len();
                candidates
            };
            let reads = partitionReads(candidates, padded.getStart(), header, cap, random)?;
            consume(toAssemblyRegionFromReads(
                &boundary, reads, header.clone(), maxLength.is_some(),
            )?)?;
        }
        Ok(())
    }
}

/// The ordered join already inspects every incoming record once, including
/// lookahead. If its prefix is coordinate sorted and no alignment start
/// exceeds the limit, every overlapping subset has the same property.
/// PositionalDownsampler then emits the original order with no random draws.
struct OrderedStarts<'a> {
    header: &'a SAMFileHeader,
    limit: i32,
    canBypass: bool,
    contig: Option<&'a str>,
    index: i32,
    position: i32,
    count: i32,
    maxLength: i32,
}

impl<'a> OrderedStarts<'a> {
    fn new(header: &'a SAMFileHeader, limit: i32) -> Self {
        Self {
            header, limit, canBypass: limit > 0,
            contig: None, index: -1, position: 0, count: 0, maxLength: 0,
        }
    }

    fn observe(&mut self, read: &'a SAMRecord, start: i32, size: i32) {
        if !self.canBypass { return; }
        self.maxLength = self.maxLength.max(size);
        let contig = read.getReferenceName();
        if self.contig != Some(contig) {
            let index = self.header.getSequenceIndex(contig);
            if index <= self.index {
                self.canBypass = false;
                return;
            }
            self.contig = Some(contig);
            self.index = index;
            self.position = 0;
        }
        if start <= 0 || start < self.position {
            self.canBypass = false;
        } else if start != self.position {
            self.position = start;
            self.count = 1;
        } else if self.count == self.limit {
            self.canBypass = false;
        } else {
            self.count += 1;
        }
    }

    fn cap(&self) -> i32 {
        if self.canBypass { 0 } else { self.limit }
    }
}

/// Cursor over the coordinate-sorted records. Downstream selection discards
/// any short alignments inside this candidate span that do not overlap.
struct ReadPartition<'a> {
    remaining: &'a [SAMRecord],
}

impl<'a> ReadPartition<'a> {
    fn new(reads: &'a [SAMRecord]) -> Self {
        Self { remaining: reads }
    }

    fn takeContig(&mut self, name: &str, index: i32) -> HtsResult<&'a [SAMRecord]> {
        if index < 0 { return Ok(&[]); }
        while let Some(first) = self.remaining.first() {
            if first.getReferenceIndex().map_err(sam_error)? >= index {
                break;
            }
            self.remaining = &self.remaining[1..];
        }
        let n = self.remaining.partition_point(|r| r.getReferenceName() == name);
        let (reads, tail) = self.remaining.split_at(n);
        self.remaining = tail;
        Ok(reads)
    }

    // SparkSharder.locatablesPerShard validates each mapped record on
    // entry, including the record that releases a pending shard. The next
    // pending shard consumes another record even if it is already past it.
    fn locatablesPerShard(
        &mut self, padded: &SimpleInterval, limit: i32, unwrapUserException: bool,
        unexamined: &mut &'a [SAMRecord], followingContigs: usize,
        mut starts: Option<&mut OrderedStarts<'a>>,
    ) -> HtsResult<&'a [SAMRecord]> {
        // Select the right boundary by start alone. Looking for the left
        // boundary by CIGAR first can expose an error in a later record
        // before Java has checked the size of its predecessor.
        let through = self.through(padded.getEnd());
        // In coordinate order these are exactly the records starting after
        // this padded span. Keep one validation cursor across contigs, so
        // the lookahead read is never checked again in an overlapping shard.
        let after = self.remaining.len() - through + followingContigs;
        let overlapCount = unexamined.len().saturating_sub(after);
        let advance = overlapCount + usize::from(overlapCount < unexamined.len());
        let (incoming, rest) = (*unexamined).split_at(advance);
        *unexamined = rest;
        Self::validateLengths(incoming, limit, unwrapUserException, true, starts.as_deref_mut())?;
        let maxLength = starts.filter(|s| s.canBypass).map(|s| s.maxLength);
        self.overlapPrefix(padded.getStart(), through, maxLength)
    }

    fn validateLengths(
        incoming: &'a [SAMRecord], limit: i32, unwrapUserException: bool, hasPending: bool,
        mut starts: Option<&mut OrderedStarts<'a>>,
    ) -> HtsResult<()> {
        for read in incoming {
            if !crate::read_walker_native::mapped(read) {
                // SAMRecordToGATKReadAdapter.getContig returns null. The
                // size check is skipped, but comparing a pending interval
                // to this read still calls IntervalUtils.compareContigs.
                if let Some(starts) = starts.as_deref_mut() {
                    starts.canBypass = false;
                }
                if hasPending {
                    return Err(Failure(3, "java.lang.IllegalArgumentException: Can't do comparison because Locatables' contigs not found in sequence dictionary".into()));
                }
                continue;
            }
            let start = read.getAlignmentStart();
            let end = read.getAlignmentEnd().map_err(sam_error)?;
            let size = end.wrapping_sub(start).wrapping_add(1);
            if let Some(starts) = starts.as_deref_mut() {
                if end < start {
                    // Zero reference length or an overflowing end. The
                    // normal sampler and region checks handle these records.
                    starts.canBypass = false;
                } else {
                    starts.observe(read, start, size);
                }
            }
            if size > limit {
                let label = crate::positional_downsampler_native::shared::commonToString(read)?;
                let message = format!("Max size of locatable exceeded. Max size is {limit}, but locatable size is {size}. Try increasing shard size and/or padding. Locatable: {label}");
                return Err(if unwrapUserException {
                    crate::variant_walker::native::user(message)
                } else {
                    Failure(3, format!("org.broadinstitute.hellbender.exceptions.UserException: {message}"))
                });
            }
        }
        Ok(())
    }

    fn through(&self, end: i32) -> usize {
        self.remaining.partition_point(|r| r.getAlignmentStart() <= end)
    }

    // The entire second-join input has been checked for coordinate
    // order. Consecutive padded intervals usually advance by a small
    // number of reads. Look nearby before searching the whole tail.
    fn throughFrom(&self, end: i32, previous: usize) -> usize {
        let (seen, tail) = self.remaining.split_at(previous);
        if seen.last().is_some_and(|r| r.getAlignmentStart() > end) {
            return seen.partition_point(|r| r.getAlignmentStart() <= end);
        }
        if tail.first().is_none_or(|r| r.getAlignmentStart() > end) {
            return previous;
        }
        let mut low = 1;
        let mut high = 16;
        while high < tail.len() && tail[high].getAlignmentStart() <= end {
            low = high + 1;
            high = high.saturating_mul(4);
        }
        let window = &tail[low..high.min(tail.len())];
        previous + low + window.partition_point(|r| r.getAlignmentStart() <= end)
    }

    fn overlapPrefix(
        &mut self, start: i32, through: usize, maxLength: Option<i32>,
    ) -> HtsResult<&'a [SAMRecord]> {
        let prefix = &self.remaining[..through];
        // The bound is available only for positive, ordered starts already
        // checked by the join. A read of length L starting at start-L
        // ends at start-1, so that entire prefix can be skipped. The
        // remaining ends need not be sorted: one long alignment may
        // straddle several shorter ones.
        let mut skipped = match maxLength {
            Some(longest) if start > longest => {
                let before = start - longest;
                prefix.partition_point(|r| r.getAlignmentStart() <= before)
            }
            _ => 0,
        };
        while skipped < through {
            if prefix[skipped].getAlignmentEnd().map_err(sam_error)? >= start {
                break;
            }
            skipped += 1;
        }
        self.remaining = &self.remaining[skipped..];
        Ok(&self.remaining[..through - skipped])
    }
}

struct CheckedGaussian<'a> {
    inner: &'a mut Random,
    used: bool,
}

impl crate::utils::GaussianSource for CheckedGaussian<'_> {
    fn nextGaussian(&mut self) -> f64 {
        self.used = true;
        self.inner.nextGaussian()
    }
}

struct Partition<'a> {
    tool: &'a HaplotypeCallerSpark<'a>,
    resources: TaskResources<'a>,
    strict: std::vec::IntoIter<StrictPlan<'a>>,
    blocks: Option<GVCFBlockCombiner>,
    tasks: std::vec::IntoIter<AssemblyTask>,
    multiple: bool,
    randomOwner: Option<usize>,
    started: bool,
}

impl VariantSource for Partition<'_> {
    fn started(&self) -> bool { self.started }
    fn noPartitions(&self) -> bool { false }
    fn hasNextPartition(&self) -> bool { self.tasks.len() > 0 }

    fn getVariants(&mut self, mut emit: impl FnMut(VariantContext) -> HtsResult<()>) -> HtsResult<()> {
        if self.started {
            if let Some(blocks) = self.blocks.as_mut() {
                // GVCFBlockCombiningIterator starts afresh per partition.
                // Retain only the validated ranges and the empty buffer.
                blocks.resetForPartition();
            }
        }
        self.started = true;
        let task = self.tasks.next();
        let reuse = self.hasNextPartition() && self.tool.canReuseReference();
        self.resources.discovery.reuse = reuse;
        self.resources.calling.reuse = reuse;
        let strict = self.strict.next();
        let Some(blocks) = self.blocks.as_mut() else {
            return self.tool.assemblyTask(
                task.as_ref(), self.multiple, &mut self.randomOwner, strict, &mut self.resources, emit,
            );
        };
        self.tool.assemblyTask(task.as_ref(), self.multiple, &mut self.randomOwner, strict, &mut self.resources, |call| {
            blocks.submit(call)?;
            if blocks.hasFinalizedItems() {
                for v in blocks.drainFinalizedItems() { emit(v)?; }
            }
            Ok(())
        })?;
        blocks.signalEndOfInput()?;
        for v in blocks.drainFinalizedItems() { emit(v)?; }
        Ok(())
    }
}
