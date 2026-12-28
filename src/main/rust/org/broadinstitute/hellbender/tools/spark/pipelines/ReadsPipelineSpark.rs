//! Local ReadsPipelineSpark with a single reducer and shared HC options.
#![allow(non_snake_case)]
use crate::{
    apply_bqsr_unique_arguments::ApplyBQSRUniqueArgumentCollection,
    base_recalibration_engine::native::{BaseRecalibrationEngine, Execution},
    bqsr_read_transformer::BQSRReadTransformer,
    bwa_mem_index_cache::BwaMemIndex,
    bwa_spark_engine::BwaSparkEngine,
    failure::{Failure, HtsResult},
    feature_input::native::FeatureInput,
    gatk_spark_tool::{bamPartitionSplitSize, GATKSparkTool},
    haplotype_caller_engine_native::{getStandardHaplotypeCallerAnnotationGroups, HCReadFilters},
    haplotype_caller_native::{caller_arguments::integer, native_features::CallerOverlaps},
    haplotype_caller_spark::{CallerSettings, Contamination, HaplotypeCallerSpark, CONTAMINATION_ARGUMENTS},
    join_reads_with_variants::{JoinReadsWithVariants, KnownSiteInputs},
    mark_duplicates_spark::{self, Options},
    read_coordinate_comparator_native::ReadCoordinateComparator,
    read_query_name_comparator::ReadQueryNameComparator,
    read_walker_native::{read_filter::ReadFilter, sam::withSparkReadFilters, Filter},
    reads_spark_sink::{self, ReadsSparkSink, WriteArguments},
    reads_spark_source::ReadsSparkSource,
    recalibration_arguments::RecalibrationArgumentCollection,
    recalibration_report::RecalibrationReport,
    reference_context_native::ReferenceContext,
    shard::divideIntervalIntoShards,
    simple_interval::SimpleInterval,
    spark_command_line_program::SparkCommandLineProgram,
    spark_utils::sortUsingElementsAsKeys,
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{GroupOrder, SAMFileHeader, SAMRecord, SAMSequenceDictionary, SortOrder},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{path::Path, sync::Arc};

pub struct ReadsPipelineSpark;

pub use crate::haplotype_caller_spark::HaplotypeCallerSparkInput;

impl ReadsPipelineSpark {
    pub fn requiresReads(&self) -> bool { true }
    pub fn requiresReference(&self) -> bool { true }
    pub fn useVariantAnnotations(&self) -> bool { true }

    pub fn getDefaultVariantAnnotationGroups(&self) -> &'static [&'static str] {
        getStandardHaplotypeCallerAnnotationGroups()
    }

    fn makeVariantAnnotations(
        &self,
        args: &ParsedArguments,
        referenceConfidence: bool,
    ) -> HtsResult<Vec<&'static str>> {
        HaplotypeCallerSpark::makeVariantAnnotations(
            args, referenceConfidence,
        )
    }

    /// Execute both stages. Only output from the Rust Spark caller may
    /// complete the pipeline; preparing the reads is an intermediate result.
    pub fn run(
        &self, argv: &[String], index: Option<Arc<BwaMemIndex>>,
    ) -> HtsResult<()> {
        let usage = crate::main_program::ToolUsage::ReadsPipelineSpark;
        let mut specs = Self::arguments();
        specs.extend_from_slice(CONTAMINATION_ARGUMENTS);
        let parsed = CommandLineArgumentParser::new(&specs).parseArguments(argv)
            .map_err(|e| {
                usage.print_parse_error_usage();
                Failure(1, e.message)
            })?;
        if usage.handle_special_arguments(&parsed)? {
            return Ok(());
        }
        let prepared = (|| {
            let contamination = Contamination::parse(&parsed)?;
            let batch = self.prepareParsed(&parsed, argv, index)?;
            Ok::<_, Failure>((batch, contamination))
        })();
        if matches!(&prepared, Err(problem) if problem.0 == 1) {
            usage.print_parse_error_usage();
        }
        let (batch, contamination) = prepared?;
        HaplotypeCallerSpark::callPipeline(
            &batch, contamination, parsed.get("use-jdk-deflater") == Some("true"),
        )
    }

    /// A supplied index must already be resolved for this reference. The
    /// owner of the BWA index cache is responsible for its lifetime.
    pub fn prepare(
        &self,
        argv: &[String],
        index: Option<Arc<BwaMemIndex>>,
    ) -> HtsResult<HaplotypeCallerSparkInput> {
        let specs = Self::arguments();
        let parsed = CommandLineArgumentParser::new(&specs).parseArguments(argv)
            .map_err(|e| Failure(1, e.message))?;
        self.prepareParsed(&parsed, argv, index)
    }

    fn arguments() -> Vec<Spec<'static>> {
        let mut specs = vec![
            Spec::new("align", "", true, false),
            Spec::new("output-bam", "", false, false),
            Spec::new("bwa-mem-index-image", "image", false, false),
            Spec::new("single-end-alignment", "se", true, false),
            Spec::new("population-callset", "population", false, false).taggable(),
            Spec::new("num-reference-samples-if-no-call", "", false, false),
            Spec::new("bam-writer-type", "", false, false),
            Spec::new("alleles", "", false, false).taggable(),
            Spec::new("force-call-filtered-alleles", "genotype-filtered-alleles", true, false),
        ];
        specs.extend(crate::base_recalibrator_spark::ARGUMENTS);
        specs.extend(crate::mark_duplicates_spark_arguments::ARGUMENTS);
        specs.extend(crate::recalibration_arguments::ARGUMENTS);
        specs.extend(crate::apply_bqsr_unique_arguments::ARGUMENTS);
        CallerSettings::addArguments(&mut specs);
        #[cfg(feature = "htsjdk-libdeflate")]
        specs.push(reads_spark_sink::USE_JDK_DEFLATER);
        for spec in &mut specs {
            if matches!(spec.name, "known-sites" | "output" | "reference" | "input") {
                // As in Barclay, plugin resolution precedes required checks.
                spec.required = false;
            }
            // GATKPath and FeatureInput implement TaggedArgument. The String
            // arguments --known-sites, --output and --output-bam do not.
            if matches!(spec.name, "dbsnp" | "comparison" | "read-index"
                | "reference" | "input" | "tmp-dir")
            {
                spec.taggable = true;
            }
        }
        specs
    }

    fn feature<'a>(
        args: &'a ParsedArguments<'_>, key: &str,
    ) -> HtsResult<Option<FeatureInput<'a>>> {
        let Some(raw) = args.get(key) else { return Ok(None) };
        let tag = args.tags(key).first().and_then(Option::as_deref);
        if raw == "null" && tag.is_none() { return Ok(None); }
        let input = FeatureInput::from_argument(raw, tag)?;
        if !input.asHtsPath().getScheme().eq_ignore_ascii_case("file") {
            return Err(Failure(69, format!("Native ReadsPipelineSpark requires a local --{key} input")));
        }
        Ok(Some(input))
    }

    fn validateRequiredCollections(args: &ParsedArguments<'_>, argv: &[String]) -> HtsResult<()> {
        // Barclay checks for the clear token before resolving tag surrogates
        // or expanding a list. A tagged "null" or a literal line is a path.
        let mut nullInputs = 0;
        let mut laterExpansion = false;
        for item in args.occurrences() {
            match item {
                ("known-sites", Some("null")) => {
                    return Err(Failure(1, "Non \"null\" value must be provided for 'known-sites'".into()));
                }
                ("input", Some("null")) => nullInputs += 1,
                ("input", Some(path)) if nullInputs != 0 => {
                    laterExpansion |= path.ends_with(".list") || path.ends_with(".args");
                }
                _ => (),
            }
        }
        if nullInputs == 0 { return Ok(()); }
        let literals = args.values("input").iter().zip(args.tags("input"))
            .filter(|(value, tag)| value.as_str() == "null" && tag.is_some()).count();
        if literals < nullInputs || (laterExpansion && argv.windows(2).any(|pair| {
            matches!(pair[0].as_str(), "-I" | "--I" | "-input" | "--input") && pair[1] == "null"
        })) {
            return Err(Failure(1, "Non \"null\" value must be provided for 'I/input'".into()));
        }
        if laterExpansion && args.has("arguments_file") {
            // Parsed occurrences omit the original tags. If a list contributed
            // a tagged "null", it can hide a clear from a nested argument file.
            let direct = argv.windows(2).filter(|pair| {
                pair[1] == "null" && pair[0].split_once(':').is_some_and(|(name, _)|
                    matches!(name, "-I" | "--I" | "-input" | "--input"))
            }).count();
            if direct < nullInputs {
                return Err(Failure(69, "Cannot resolve a null reads input from an argument file followed by a tagged list".into()));
            }
        }
        Ok(())
    }

    fn prepareParsed(
        &self, args: &ParsedArguments<'_>, argv: &[String], index: Option<Arc<BwaMemIndex>>,
    ) -> HtsResult<HaplotypeCallerSparkInput> {
        Self::validateRequiredCollections(args, argv)?;
        let caller = CallerSettings::new(args)?;
        let supportVariants = Self::feature(args, "population-callset")?;
        let numRefIfMissing = integer(args, "num-reference-samples-if-no-call", 0)?;
        // AssemblyBasedCallerUtils.createBamWriter consults the enum only
        // for HC --bam-output. The pipeline's --output-bam writes BQSR reads
        // independently, but Barclay still binds the enum before traversal.
        if let Some(value) = args.get("bam-writer-type") {
            const TYPES: [&str; 4] = [
                "ALL_POSSIBLE_HAPLOTYPES", "CALLED_HAPLOTYPES",
                "NO_HAPLOTYPES", "CALLED_HAPLOTYPES_NO_READS",
            ];
            if value != "null" && !TYPES.contains(&value) {
                let allowed = TYPES.join(", ");
                return Err(Failure(1, format!(
                    "Argument bam-writer-type has a bad value: {value}. '{value}' is not a valid value for WriterType. Allowed values are Possible values: {{{allowed}}} "
                )));
            }
        }
        let alleles = Self::feature(args, "alleles")?;
        let split = bamPartitionSplitSize(args)?;
        // Barclay binds numeric fields before resolving the plugin descriptors.
        // The mutual exclusion check belongs to the subsequent validation pass.
        let reducers = integer(args, "num-reducers", 0)?;
        let granularity = args.get("splitting-index-granularity");
        if granularity == Some("null") {
            return Err(Failure(1,
                "Illegal argument value: Argument 'splitting-index-granularity' is not a nullable argument type.".into(),
            ));
        }
        let settings = reads_spark_sink::bindOutput(args, None, reducers, granularity)?;
        let (filters, annotations) = withSparkReadFilters(
            args, &["WellformedReadFilter"], 0, || {
                let annotations = self.makeVariantAnnotations(args, caller.mode != "NONE")?;
                for name in ["known-sites", "output", "reference", "input"] {
                    if args.get(name).is_none() {
                        return Err(Failure(1, format!(
                            "Argument {name} was missing: Argument '{name}' is required"
                        )));
                    }
                }
                reads_spark_sink::validateOutputMutex(args)?;
                Ok(annotations)
            },
        )?;
        let tmpDir = args.get("tmp-dir").filter(|raw| {
            *raw != "null" || args.tags("tmp-dir").first().is_some_and(Option::is_some)
        });
        crate::command_line_program_native::checkTempDir(tmpDir)?;
        if args.get("bam-output").is_some_and(|raw| raw != "null") {
            return Err(Failure(69, "Native ReadsPipelineSpark cannot yet honor --bam-output".into()));
        }
        let program = SparkCommandLineProgram::new("ReadsPipelineSpark", args);
        program.doWorkWithProperties(args, reads_spark_sink::takeUMask, |context, mask| {
            let reference = HtsPath::new(args.get("reference").ok_or("Missing reference")?)
                .map_err(user)?;
            let (path, dictionary) = GATKSparkTool::initializeReference(&reference)?;
            let align = args.get("align") == Some("true");
            let mut overlapHeaders = None;
            let mut knownSites = KnownSiteInputs::new(args.values("known-sites"));
            let initial = GATKSparkTool::initializeReadsWithFeatures(
                args, filters, context.workers, context.javaSerializer, split, Some(path),
                self.validateSequenceDictionaries(align, &dictionary),
                || {
                    // GenotypeCalculationArgumentCollection precedes the
                    // HC ploidy, overlap and force-call tracks in Barclay.
                    if let Some(input) = &supportVariants {
                        knownSites.checkSparkInput(input.getRawInputString(), input.getTag())?;
                    }
                    caller.hcArgs.validatePloidyInput()?;
                    overlapHeaders = CallerOverlaps::openSparkHeaders(
                        args, supportVariants.as_ref(), alleles.as_ref(),
                        |raw, tag| knownSites.checkSparkInput(raw, tag),
                    )?;
                    Ok(())
                },
            )?;
            let settings = settings.withUMask(mask)?;
            self.runTool(
                initial, args, path, dictionary, caller, settings, split, index,
                annotations, overlapHeaders, supportVariants.as_ref().map(|_| numRefIfMissing), knownSites,
            )
        })
    }

    // GATKSparkTool validates the dictionary it receives when opening the reads.
    // An unaligned input need not carry any reference sequences.
    fn validateSequenceDictionaries<'a>(
        &self,
        align: bool,
        dictionary: &'a SAMSequenceDictionary,
    ) -> Option<&'a SAMSequenceDictionary> {
        (!align).then_some(dictionary)
    }

    #[allow(clippy::too_many_arguments)]
    fn runTool(
        &self,
        initial: GATKSparkTool,
        args: &ParsedArguments,
        referenceFileName: &Path,
        sequenceDictionary: SAMSequenceDictionary,
        caller: CallerSettings,
        settings: WriteArguments,
        split: i32,
        index: Option<Arc<BwaMemIndex>>,
        annotations: Vec<&'static str>,
        overlapHeaders: Option<Box<CallerOverlaps<()>>>,
        populationPriors: Option<i32>,
        knownSites: KnownSiteInputs<'_>,
    ) -> HtsResult<HaplotypeCallerSparkInput> {
        let source = initial.reads.ok_or("Missing reads")?;
        let input = HtsPath::new(args.get("input").ok_or("Missing reads")?).map_err(user)?;
        if initial.intervals.is_some() && !source.hasIndex() {
            let uri = input.getURI().replacen("file:///", "file:/", 1);
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: Intervals set but no index file found for {uri}")));
        }
        let length = input.toPath().map_err(user)?.metadata().map_err(user)?.len();
        if settings.getRecommendedNumReducers(length) != 1 {
            return Err(Failure(69, "ReadsPipelineSpark currently requires one local reducer.".into()));
        }
        let bqsrArgs = RecalibrationArgumentCollection::new(args)?;
        let applyArgs = ApplyBQSRUniqueArgumentCollection::new(args)?;
        let mut markArgs = Options::forAlignment(args)?;
        let sites = knownSites.join()?;
        let originalHeader = source.sharedHeader();
        let align = args.get("align") == Some("true");
        let paired = align && args.get("single-end-alignment") != Some("true");
        let bwaEngine = if align {
            let idx = index.ok_or_else(|| Failure(69, "A resolved BWA index is required for --align.".into()))?;
            Some(BwaSparkEngine::new(idx, originalHeader.clone(), Some(&sequenceDictionary))?)
        } else {
            None
        };
        let header = bwaEngine.as_ref().map(BwaSparkEngine::getHeader)
            .unwrap_or(&originalHeader).clone();
        let grouped = header.getSortOrder() == SortOrder::queryname
            || header.getGroupOrder() == GroupOrder::query;
        let (bytes, parts) = ReadsSparkSource::bamPartitionLayout(
            length, split, args.get("use-nio") == Some("true"),
        );
        // A reducer count of one affects the two sorts, not the input
        // mapPartitions. Keep the BWA batch and read-name groups intact.
        let (mut alignedReads, mut sizes) = if parts > 1 && (align || grouped || source.readNameGrouped) {
            if !input.isBam() || initial.unmapped || initial.javaSerializer
                || !settings.explicitSingleReducer()
            {
                return Err(Failure(69, "Split alignment or query-grouped input needs a local BAM and one explicit reducer.".into()));
            }
            splitInputs(
                source, initial.filters, initial.intervals.as_deref(), (bytes, parts),
                &originalHeader, &header, bwaEngine.as_ref(), paired,
            )?
        } else {
            let mut filters = initial.filters;
            let mut records = Vec::new();
            source.forEachOwnedRead(
                if paired { Vec::new() } else { std::mem::take(&mut filters) },
                initial.intervals.as_deref(), initial.unmapped,
                |read| { records.push(read); Ok(()) },
            )?;
            let reads = if let Some(engine) = &bwaEngine {
                let aligned = if paired {
                    let mut filter = ReadFilter::fromList(&mut filters, header.getSequenceDictionary())?;
                    let mut reads = engine.alignPaired(&records)?;
                    retainPassing(&mut reads, |read| filter.test(read))?;
                    reads
                } else {
                    engine.alignUnpaired(&records)?
                };
                drop(records);
                aligned
            } else {
                records
            };
            let count = reads.len();
            (reads, vec![count])
        };
        // The shared cache owns its own index. Only relinquish this
        // invocation's reference after the final alignment partition.
        drop(bwaEngine);
        // Query-grouped input keeps the original partition IDs. An
        // actual query-name sort, with one reducer, creates a single group.
        if !grouped {
            sizes = sortUsingElementsAsKeys(&mut alignedReads, 1, 0, |a, b| {
                ReadQueryNameComparator.compare(a, b).map(|i| i.cmp(&0))
            })?;
        }
        mark_duplicates_spark::mark(&mut alignedReads, &sizes, &header, &mut markArgs, args)?;
        drop(sizes);
        drop(markArgs);
        let mut readsHeader = header.tryClone().map_err(user)?;
        readsHeader.setSortOrder(SortOrder::coordinate);
        sortReadsAccordingToHeader(&mut alignedReads, &readsHeader);
        let mut finalReads = alignedReads;
        let report = recalibrate(&finalReads, &originalHeader, referenceFileName, sites, &bqsrArgs)?;
        let mut transformer = BQSRReadTransformer::new(
            originalHeader, report, applyArgs.toApplyBQSRArgumentCollection(&bqsrArgs),
        )?;
        for read in &mut finalReads {
            transformer.apply(read)?;
        }
        // The recalibration report and covariate buffers are no longer
        // needed when sorting the optional BAM or building caller shards.
        drop(transformer);
        if let Some(bam) = args.get("output-bam").filter(|raw| *raw != "null") {
            ReadsSparkSink::writeRecalibratedReads(&finalReads, args, header.clone(), settings, bam)?;
        }
        // The caller uses its own standard filters regardless of the input
        // filter overrides. It receives coordinate order even for queryname BAM.
        let empty = ParsedArguments::default();
        let mut hc = HCReadFilters::new(&empty, header.getSequenceDictionary())?;
        retainPassing(&mut finalReads, |read| hc.test(read))?;
        let CallerSettings { walker, hcArgs, mode } = caller;
        let shardingArgs = walker.shardingArgs;
        let mut intervalShards = Vec::new();
        let mut divide = |interval: &SimpleInterval| -> HtsResult<()> {
            let mut it = divideIntervalIntoShards(
                interval, shardingArgs.readShardSize, shardingArgs.readShardPadding, &sequenceDictionary,
            )?;
            while let Some(shard) = it.nextBoundary()? {
                intervalShards.push(shard);
            }
            Ok(())
        };
        if let Some(intervals) = &initial.intervals {
            for interval in intervals { divide(interval)?; }
        } else {
            for sequence in sequenceDictionary.getSequences() {
                let interval = SimpleInterval::new(sequence.getSequenceName(), 1, sequence.getSequenceLength())
                    .map_err(|e| Failure(3, e.to_string()))?;
                divide(&interval)?;
            }
        }
        Ok(HaplotypeCallerSparkInput {
            filteredReadsForHC: finalReads,
            readsHeader: Arc::new(readsHeader),
            sequenceDictionary,
            // Keep the resolved local path also used by BQSR. In particular,
            // a file: URI is not a filesystem path for the HC FASTA reader.
            reference: referenceFileName.to_str().ok_or("Invalid reference path")?.to_owned(),
            intervalShards,
            shardingArgs,
            assemblyRegionArgs: walker.assemblyRegionArgs,
            hcArgs,
            output: args.get("output").ok_or("Missing output")?.to_owned(),
            annotations,
            overlapHeaders, populationPriors,
            strict: walker.strict,
            outputPermissions: Some(settings.permissions),
            createOutputVariantIndex: args.get("create-output-variant-index") != Some("false"),
            emitReferenceConfidence: mode.to_owned(),
        })
    }
}

/// Coordinate order for the marked GATK reads going to BQSR and HC.
/// The optional BAM sink orders SAM records independently. Use a stable
/// permutation so sorting does not keep a scratch buffer of whole records.
fn sortReadsAccordingToHeader(reads: &mut [SAMRecord], header: &SAMFileHeader) {
    let comparator = ReadCoordinateComparator { header };
    if reads.windows(2).all(|pair| !comparator.compare(&pair[0], &pair[1]).is_gt()) {
        return;
    }
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by(|&a, &b| comparator.compare(&reads[a], &reads[b]));
    applyOrder(reads, order);
}

fn applyOrder(reads: &mut [SAMRecord], mut order: Vec<usize>) {
    // order[destination] gives the read's original position. Complete
    // each cycle once, marking its entries as fixed in the same buffer.
    for start in 0..order.len() {
        let mut dst = start;
        while order[dst] != start {
            let src = order[dst];
            reads.swap(dst, src);
            order[dst] = dst;
            dst = src;
        }
        order[dst] = dst;
    }
}

/// Without BWA, the partition sizes and the concatenation are all that
/// MarkDuplicatesSpark needs. In file order the latter is usually ready
/// as soon as the last input partition has been consumed.
struct InputWithoutBwa {
    records: Vec<SAMRecord>,
    sizes: Vec<usize>,
    last: usize,
    // Allocated only when a surviving read goes to an earlier partition.
    // Each pair gives a destination partition and an input run's start.
    runs: Vec<(usize, usize)>,
}

impl InputWithoutBwa {
    fn new(parts: usize) -> HtsResult<Self> {
        let mut sizes = Vec::new();
        sizes.try_reserve_exact(parts)
            .map_err(|_| Failure(3, "Too many BAM input partitions".into()))?;
        sizes.resize(parts, 0);
        Ok(Self { records: Vec::new(), sizes, last: 0, runs: Vec::new() })
    }

    fn push(&mut self, target: usize, read: SAMRecord) {
        if target != self.last {
            if target < self.last && self.runs.is_empty() {
                // Before the first inversion every nonempty destination
                // had exactly one run. Recover their starts from counts.
                let mut start = 0;
                for (part, &count) in self.sizes[..=self.last].iter().enumerate() {
                    if count != 0 {
                        self.runs.push((part, start));
                        start += count;
                    }
                }
            }
            if !self.runs.is_empty() {
                self.runs.push((target, self.records.len()));
            }
            self.last = target;
        }
        self.sizes[target] += 1;
        self.records.push(read);
    }

    fn finish(mut self) -> (Vec<SAMRecord>, Vec<usize>) {
        if !self.runs.is_empty() {
            // Concatenate in partition order, preserving encounter order
            // within each destination. Empty partitions keep their IDs.
            let mut next = Vec::with_capacity(self.sizes.len());
            let mut offset = 0;
            for &count in &self.sizes {
                next.push(offset);
                offset += count;
            }
            let mut order = vec![0; self.records.len()];
            let ends = self.runs.iter().skip(1).map(|&(_, start)| start)
                .chain(std::iter::once(self.records.len()));
            for (&(part, start), end) in self.runs.iter().zip(ends) {
                let dst = &mut next[part];
                for src in start..end {
                    order[*dst] = src;
                    *dst += 1;
                }
            }
            applyOrder(&mut self.records, order);
        }
        (self.records, self.sizes)
    }
}

/// The input split, not the number of reducers, determines the reads
/// presented to each BWA invocation. In particular, paired-end insert
/// statistics are estimated independently inside each batch.
#[allow(clippy::too_many_arguments)]
fn splitInputs(
    mut source: ReadsSparkSource,
    mut filters: Vec<(Filter<'_>, bool)>,
    intervals: Option<&[SimpleInterval]>,
    (bytes, parts): (u64, usize),
    inputHeader: &SAMFileHeader,
    alignedHeader: &SAMFileHeader,
    bwa: Option<&BwaSparkEngine>,
    paired: bool,
) -> HtsResult<(Vec<SAMRecord>, Vec<usize>)> {
    let mut direct = if bwa.is_none() && !paired {
        Some(InputWithoutBwa::new(parts)?)
    } else {
        None
    };
    let mut batches = Vec::<Vec<SAMRecord>>::new();
    if direct.is_none() {
        batches.try_reserve_exact(parts)
            .map_err(|_| Failure(3, "Too many BAM input partitions".into()))?;
        batches.resize_with(parts, Vec::new);
    }
    let mut groups = source.fixPartitionsIfQueryGrouped();
    source.includeFileSource()?;
    let mut before = if paired {
        None
    } else {
        filters.retain(|(filter, inverted)| *inverted || !matches!(filter, Filter::AllowAll));
        Some(ReadFilter::fromList(&mut filters, inputHeader.getSequenceDictionary())?)
    };
    source.forEachOwnedRead(Vec::new(), intervals, false, |mut read| {
        let physical = ReadsSparkSource::bamPartitionIndex(&read, bytes, parts)?;
        // ReadsSparkSource transfers a partition's entire leading name
        // group before the GATK filter sees its first read.
        let target = match &mut groups {
            Some(groups) => groups.putReadsWithTheSameNameInTheSamePartition(
                physical, read.getReadName(),
            ),
            None => physical,
        };
        if let Some(filter) = &mut before {
            if !filter.test(&read)? { return Ok(()); }
        }
        read.setFileSource(None);
        match &mut direct {
            Some(input) => input.push(target, read),
            None => batches[target].push(read),
        }
        Ok(())
    })?;
    drop(before);
    if let Some(input) = direct {
        return Ok(input.finish());
    }
    let mut after = if paired {
        Some(ReadFilter::fromList(&mut filters, alignedHeader.getSequenceDictionary())?)
    } else {
        None
    };
    let mut sizes = Vec::with_capacity(parts);
    let mut combined = Vec::new();
    for batch in batches {
        let mut aligned = match bwa {
            Some(engine) if paired => engine.alignPaired(&batch)?,
            Some(engine) => engine.alignUnpaired(&batch)?,
            None => batch,
        };
        if let Some(filter) = &mut after {
            retainPassing(&mut aligned, |read| filter.test(read))?;
        }
        sizes.push(aligned.len());
        if combined.is_empty() {
            combined = aligned;
        } else {
            combined.append(&mut aligned);
        }
    }
    Ok((combined, sizes))
}

fn retainPassing(
    reads: &mut Vec<SAMRecord>,
    mut test: impl FnMut(&SAMRecord) -> HtsResult<bool>,
) -> HtsResult<()> {
    let mut error = None;
    reads.retain(|read| {
        if error.is_some() { return false; }
        match test(read) {
            Ok(keep) => keep,
            Err(e) => { error = Some(e); false }
        }
    });
    error.map_or(Ok(()), Err)
}

fn recalibrate(
    reads: &[SAMRecord],
    header: &SAMFileHeader,
    path: &Path,
    mut sites: JoinReadsWithVariants,
    options: &RecalibrationArgumentCollection,
) -> HtsResult<RecalibrationReport> {
    let mut training = [
        Filter::MappingQualityNotZero, Filter::MappingQualityAvailable, Filter::Mapped,
        Filter::NotSecondaryAlignment, Filter::NotDuplicate, Filter::PassesVendorQualityCheck,
    ].map(|f| (f, false));
    let mut filter = ReadFilter::fromList(&mut training, header.getSequenceDictionary())?;
    let mut reference = ReferenceContext::new(path)?;
    let mut engine = BaseRecalibrationEngine::new(options, header, Execution::SparkWorker)?;
    let pass = reads.iter().try_for_each(|read| {
        if filter.test(read)? {
            let known = sites.getVariantsOverlappingRead(read)?;
            engine.processBorrowedRead(read, &mut reference, known)?;
        }
        Ok::<(), Failure>(())
    });
    let closed = (sites.close(), reference.close());
    pass?;
    closed.0?;
    closed.1?;
    RecalibrationReport::fromReport(engine.finalizeData()?)
}
