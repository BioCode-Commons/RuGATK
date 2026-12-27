//! Postprocessing of local GermlineCNVCaller shards with the original Python segmenter.
#![allow(non_snake_case)]
use crate::{
    abstract_locatable_collection::getShardedCollectionSortOrder,
    baseline_copy_number_collection::BaselineCopyNumberCollection,
    copy_number_argument_validation_utils::{
        getCanonicalPath, illegalArgument, validateInputs, validateOutputFiles, withGermlineScript,
    },
    copy_number_posterior_distribution_collection::CopyNumberPosteriorDistributionCollection,
    copy_number_sample_metadata::SampleMetadata,
    failure::HtsResult,
    gatk_tool_native::sequences,
    germline_cnv_caller::checkEnvironment,
    germline_cnv_interval_variant_composer::GermlineCNVIntervalVariantComposer,
    germline_cnv_naming_constants::*,
    germline_cnv_segment_variant_composer::GermlineCNVSegmentVariantComposer,
    germline_cnv_variant_composer::GermlineCNVVariantComposer,
    hybrid_advi_argument_collection::{argumentDouble, boundInteger},
    integer_copy_number_segment::IntegerCopyNumberSegment,
    integer_copy_number_segment_collection::IntegerCopyNumberSegmentCollection,
    integer_copy_number_state::IntegerCopyNumberState,
    interval_copy_number_genotyping_data::IntervalCopyNumberGenotypingData,
    linear_copy_ratio::LinearCopyRatio,
    linear_copy_ratio_collection::LinearCopyRatioCollection,
    locatable_metadata::LocatableMetadata,
    non_locatable_double_collection::NonLocatableDoubleCollection,
    overlapping_integer_copy_number_segment_collection::OverlappingIntegerCopyNumberSegmentCollection,
    python_script_executor::PythonScriptExecutor,
    reference_context_native::ReferenceContext,
    reference_utils_native::loadFastaDictionary,
    required_interval_argument_collection::resolveIntervals,
    sequence_dictionary_utils::validateDictionaries,
    simple_interval_collection::SimpleIntervalCollection,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    variant_walker::native::user,
    variant_walker_base_native::{
        getDefaultToolVCFHeaderLines, internal, writerError, VariantWalkerBase,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::SAMSequenceDictionary,
    variant::{variantcontext::writer::VariantContextWriter, vcf::VCFMetadataLine},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    collections::HashSet,
    fs,
    path::{Path, PathBuf},
};

pub const SEGMENT_GERMLINE_CNV_CALLS_PYTHON_SCRIPT: &str = "segment_gcnv_calls.py";
const SOURCE: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/segment_gcnv_calls.py"
));
const CALLS: &str = "calls-shard-path";
const MODEL: &str = "model-shard-path";
const PLOIDY: &str = "contig-ploidy-calls";
const INDEX: &str = "sample-index";
const INTERVALS: &str = "output-genotyped-intervals";
const SEGMENTS: &str = "output-genotyped-segments";
const RATIOS: &str = "output-denoised-copy-ratios";
const AUTOSOMAL: &str = "autosomal-ref-copy-number";
const ALLOSOMAL: &str = "allosomal-contig";
const INPUT_VCF: &str = "input-intervals-vcf";
const CLUSTER: &str = "clustered-breakpoints";
const DUPE: &str = "duplication-qs-threshold";
const HET_DEL: &str = "het-deletion-qs-threshold";
const HOM_DEL: &str = "hom-deletion-qs-threshold";
const FREQ: &str = "site-frequency-threshold";

struct PostprocessGermlineCNVCalls {
    sampleIndex: i32,
    shardLimit: Option<i32>,
    refAutosomalCopyNumberState: IntegerCopyNumberState,
    allosomalContigSet: HashSet<String>,
    dupeQSThreshold: i32,
    hetDelQSThreshold: i32,
    homDelQSThreshold: i32,
    siteFrequencyThreshold: f64,
}
struct Shard {
    calls: PathBuf,
    model: PathBuf,
    intervals: SimpleIntervalCollection,
}
struct ShardCollections {
    calls: Vec<SimpleIntervalCollection>,
    models: Vec<SimpleIntervalCollection>,
}
struct Inputs {
    sequenceDictionary: SAMSequenceDictionary,
    sampleName: String,
    shards: Vec<Shard>,
}
impl PostprocessGermlineCNVCalls {
    fn fromArguments(args: &ParsedArguments) -> HtsResult<Self> {
        Ok(Self {
            sampleIndex: boundInteger(args, INDEX, 0, 0)?,
            #[cfg(feature = "gkl-bgzf")]
            shardLimit: Some(crate::sharding_vcf_writer_native::maxVariantsPerShard(
                args.get("max-variants-per-shard"),
            )?),
            #[cfg(not(feature = "gkl-bgzf"))]
            shardLimit: None,
            refAutosomalCopyNumberState: IntegerCopyNumberState::new(boundInteger(
                args, AUTOSOMAL, 2, 0,
            )?)?,
            allosomalContigSet: args.values(ALLOSOMAL).iter().cloned().collect(),
            hetDelQSThreshold: boundInteger(args, HET_DEL, 100, 0)?,
            homDelQSThreshold: boundInteger(args, HOM_DEL, 400, 0)?,
            dupeQSThreshold: boundInteger(args, DUPE, 50, 0)?,
            siteFrequencyThreshold: argumentDouble(args, FREQ, 0.01)?,
        })
    }
    fn validateArguments(args: &ParsedArguments) -> HtsResult<()> {
        if args.values(CALLS).len() != args.values(MODEL).len() {
            return Err(illegalArgument(
                "The number of input call shards must match the number of input model shards.",
            ));
        }
        for key in [CALLS, MODEL, PLOIDY] {
            validateInputs(args.values(key).iter().map(String::as_str))?;
        }
        validateOutputFiles(
            &[INTERVALS, SEGMENTS, RATIOS]
                .map(|key| Path::new(args.get(key).expect("required output"))),
        )
    }
    fn getIntervalCollectionsFromPaths(
        paths: &[String],
    ) -> HtsResult<Vec<SimpleIntervalCollection>> {
        paths
            .iter()
            .map(|p| {
                let path = Path::new(p).join(INTERVAL_LIST_FILE_NAME);
                SimpleIntervalCollection::fromFile(&path).map_err(|e| {
                    if matches!(path.try_exists(), Ok(false)) {
                        let full = std::env::current_dir()
                            .map(|cwd| cwd.join(&path))
                            .unwrap_or(path);
                        user(format!(
                            "Couldn\'t read file {}. Error was: The input file does not exist.",
                            full.display()
                        ))
                    } else {
                        e
                    }
                })
            })
            .collect()
    }
    fn loadShards(args: &ParsedArguments) -> HtsResult<ShardCollections> {
        Ok(ShardCollections {
            calls: Self::getIntervalCollectionsFromPaths(args.values(CALLS))?,
            models: Self::getIntervalCollectionsFromPaths(args.values(MODEL))?,
        })
    }
    fn getBestAvailableSequenceDictionary(
        calls: &[SimpleIntervalCollection],
        models: &[SimpleIntervalCollection],
    ) -> HtsResult<SAMSequenceDictionary> {
        let dict = calls
            .first()
            .ok_or_else(|| illegalArgument("The list must contain at least one collection."))?
            .getMetadata()
            .getSequenceDictionary();
        if calls
            .iter()
            .any(|c| c.getMetadata().getSequenceDictionary() != dict)
        {
            return Err(illegalArgument(
                "The SAM sequence dictionary is not the same for all of the call shards.",
            ));
        }
        if models
            .iter()
            .any(|c| c.getMetadata().getSequenceDictionary() != dict)
        {
            return Err(illegalArgument("The SAM sequence dictionary is either not the same for all of the model shards, or is different from the SAM sequence dictionary of calls shards."));
        }
        Ok(dict.clone())
    }
    fn checkForSingletonInterval(shards: &[Shard]) -> HtsResult<()> {
        // The shard and interval checks above guarantee dictionary order, including
        // at shard boundaries. Track runs across the boundary without a map per locus.
        let mut intervals = shards
            .iter()
            .flat_map(|s| s.intervals.getIntervals())
            .peekable();
        while let Some(first) = intervals.next() {
            let contig = first.getContig();
            let mut singleton = true;
            while intervals.next_if(|v| v.getContig() == contig).is_some() {
                singleton = false;
            }
            if singleton {
                return Err(illegalArgument(format!("Records contain a singleton interval on contig ({contig}). Please run FilterIntervals tool first.")));
            }
        }
        Ok(())
    }
    fn badAllosomes(
        args: &ParsedArguments,
        dict: &SAMSequenceDictionary,
    ) -> crate::failure::Failure {
        use rupicard_jdk::java::util::hash_set::HashSet as JSet;
        // Java uses new HashSet<>(list) for the argument, Collectors.toSet for the dictionary.
        // Render Java order on this failure path only.
        fn describe(args: &ParsedArguments, dict: &SAMSequenceDictionary) -> Option<String> {
            let given = JSet::fromCollection(args.values(ALLOSOMAL).iter().cloned()).ok()?;
            let mut all = JSet::new();
            for seq in dict.getSequences() {
                all.add(seq.getSequenceName()?.to_string()).ok()?;
            }
            let join = |s: &JSet<String>| {
                Some(
                    s.iter()
                        .ok()?
                        .map(String::as_str)
                        .collect::<Vec<_>>()
                        .join(", "),
                )
            };
            Some(format!(
                " (specified allosomal contigs: [{}], all contigs: [{}])",
                join(&given)?,
                join(&all)?
            ))
        }
        illegalArgument(format!("The specified allosomal contigs must be contained in the SAM sequence dictionary of the call-set{}",describe(args,dict).unwrap_or_default()))
    }
    fn sampleDir(&self, root: &Path) -> PathBuf {
        root.join(format!("{SAMPLE_PREFIX}{}", self.sampleIndex))
    }
    fn getShardSampleName(&self, shard: &Shard) -> HtsResult<String> {
        let path = self.sampleDir(&shard.calls).join(SAMPLE_NAME_TXT_FILE);
        let text = fs::read_to_string(&path).map_err(|_| {
            user(format!(
                "Bad input: Could not read the sample name text file at {}.",
                path.display()
            ))
        })?;
        let name = text.split(['\r', '\n']).next().unwrap_or("");
        if name.is_empty() {
            return Err(internal("Missing sample name"));
        }
        Ok(name.to_owned())
    }
    fn run(&self, args: &ParsedArguments) -> HtsResult<()> {
        // GATKTool.onStartup opens the master dictionary and reference before
        // the Python check, output validation and creation of either VCF.
        let master = args
            .get("sequence-dictionary")
            .map(loadFastaDictionary)
            .transpose()?;
        let mut reference = args
            .get("reference")
            .map(|raw| {
                let spec = HtsPath::new(raw).map_err(user)?;
                ReferenceContext::new(spec.toPath().map_err(user)?)
            })
            .transpose()?;
        let result = (|| {
            let intervals = args.has("intervals") || args.has("exclude-intervals");
            let validate = args.get("disable-sequence-dictionary-validation") != Some("true");
            // With no master, the best available dictionary comes from the
            // calls and models, even if a reference FASTA was provided.
            let mut loaded = None;
            let mut fromShards = None;
            if master.is_none() && (intervals || validate) {
                let shards = Self::loadShards(args)?;
                fromShards = Some(Self::getBestAvailableSequenceDictionary(
                    &shards.calls,
                    &shards.models,
                )?);
                loaded = Some(shards);
            }
            if intervals {
                let dict = master.as_ref().or(fromShards.as_ref()).expect("interval dictionary");
                let specs: Vec<_> = args.values("intervals").iter().map(String::as_str).collect();
                // The upstream tool validates traversal intervals but writes
                // both VCFs in ANYWHERE mode and visits all shard records.
                resolveIntervals(&specs, args, dict)?;
            }
            if validate {
                if let (Some(master), Some(reader)) = (&master, &reference) {
                    validateDictionaries(
                        "master sequence dictionary",
                        &sequences(master)?,
                        "reference",
                        &sequences(reader.getSequenceDictionary()?)?,
                        false,
                    )?;
                }
            }
            checkEnvironment()?;
            let inputs = self.onTraversalStart(args, master.or(fromShards), loaded)?;
            self.onTraversalSuccess(args, inputs, reference.as_mut())
        })();
        if let Some(reader) = reference {
            result.and(reader.close())
        } else {
            result
        }
    }
    fn onTraversalStart(
        &self,
        args: &ParsedArguments,
        dictionary: Option<SAMSequenceDictionary>,
        loaded: Option<ShardCollections>,
    ) -> HtsResult<Inputs> {
        Self::validateArguments(args)?;
        let ShardCollections { calls, models } = match loaded {
            Some(shards) => shards,
            None => Self::loadShards(args)?,
        };
        let sequenceDictionary = match dictionary {
            Some(dict) => dict,
            None => Self::getBestAvailableSequenceDictionary(&calls, &models)?,
        };
        let callOrder = getShardedCollectionSortOrder(&calls)?;
        let modelOrder = getShardedCollectionSortOrder(&models)?;
        let mut calls: Vec<_> = calls.into_iter().map(Some).collect();
        let mut shards = Vec::with_capacity(calls.len());
        for (i, j) in callOrder.into_iter().zip(modelOrder) {
            let intervals = calls[i].take().expect("permutation of call shards");
            if intervals != models[j] {
                return Err(illegalArgument("The interval lists found in model and call shards do not match. Make sure that the calls and model paths are provided in matching order."));
            }
            shards.push(Shard {
                calls: PathBuf::from(&args.values(CALLS)[i]),
                model: PathBuf::from(&args.values(MODEL)[j]),
                intervals,
            });
        }
        Self::checkForSingletonInterval(&shards)?;
        for contig in &self.allosomalContigSet {
            if !sequenceDictionary
                .getSequences()
                .iter()
                .any(|s| s.getSequenceName() == Some(contig.as_str()))
            {
                return Err(Self::badAllosomes(args, &sequenceDictionary));
            }
        }
        let sampleName = self.getShardSampleName(&shards[0])?;
        for shard in &shards[1..] {
            if self.getShardSampleName(shard)? != sampleName {
                return Err(internal(
                    "The sample name is not the same for all of the shards.",
                ));
            }
        }
        Ok(Inputs {
            sequenceDictionary,
            sampleName,
            shards,
        })
    }

    fn defaultHeader(args: &ParsedArguments) -> HtsResult<Vec<VCFMetadataLine>> {
        let mut lines = Vec::new();
        getDefaultToolVCFHeaderLines(
            &mut lines,
            args,
            "PostprocessGermlineCNVCalls",
            &[
                (CALLS, None),
                (MODEL, None),
                (PLOIDY, None),
                (INDEX, None),
                (AUTOSOMAL, Some("2")),
                (ALLOSOMAL, None),
                (INPUT_VCF, None),
                (CLUSTER, None),
                (INTERVALS, None),
                (SEGMENTS, None),
                (RATIOS, None),
                (HET_DEL, Some("100")),
                (HOM_DEL, Some("400")),
                (DUPE, Some("50")),
                (FREQ, Some("0.01")),
            ],
        )?;
        Ok(lines)
    }
    fn writer(
        &self,
        args: &ParsedArguments,
        inputs: &Inputs,
        option: &str,
    ) -> HtsResult<Box<dyn VariantContextWriter>> {
        VariantWalkerBase::writerWithOptions(
            args,
            &mut Some(inputs.sequenceDictionary.clone()),
            args.get(option).expect("required output"),
            true,
            true,
            self.shardLimit,
        )
    }
    fn getShardIntervalCopyNumberPosteriorData<'a>(
        &self,
        shard: &'a Shard,
        sample: &str,
        i: usize,
    ) -> HtsResult<impl Iterator<Item = IntervalCopyNumberGenotypingData> + 'a> {
        let dir = self.sampleDir(&shard.calls);
        let post = CopyNumberPosteriorDistributionCollection::fromFile(
            &dir.join(COPY_NUMBER_POSTERIOR_FILE_NAME),
        )?;
        if post.getMetadata().getSampleName() != sample {
            return Err(internal(format!("Sample name in the copy-number posterior file for shard {i} differs from the expected sample name.")));
        }
        let baseline =
            BaselineCopyNumberCollection::fromFile(&dir.join(BASELINE_COPY_NUMBER_FILE_NAME))?;
        if baseline.getMetadata().getSampleName() != sample {
            return Err(internal(format!("Sample name in the baseline copy-number file for shard {i} differs from the expected sample name.")));
        }
        let intervals = shard.intervals.getIntervals();
        for (name, len) in [
            ("copy-number posterior", post.size()),
            ("baseline copy-number", baseline.size()),
        ] {
            if intervals.len() != len {
                return Err(internal(format!("The number of entries in the {name} file for shard {i} does not match the number of entries in the shard interval list.")));
            }
        }
        Ok(intervals
            .iter()
            .cloned()
            .zip(post.intoRecords())
            .zip(baseline.intoRecords())
            .map(|((interval, p), b)| IntervalCopyNumberGenotypingData::new(interval, p, b)))
    }
    fn generateIntervalsVCFFileFromAllShards(
        &self,
        args: &ParsedArguments,
        inputs: &Inputs,
    ) -> HtsResult<()> {
        let mut writer = self.writer(args, inputs, INTERVALS)?;
        let mut composer = GermlineCNVIntervalVariantComposer::new(
            writer.as_mut(),
            inputs.sampleName.clone(),
            self.refAutosomalCopyNumberState,
            self.allosomalContigSet.clone(),
        );
        composer
            .composeVariantContextHeader(&inputs.sequenceDictionary, Self::defaultHeader(args)?)?;
        for (i, shard) in inputs.shards.iter().enumerate() {
            for d in self.getShardIntervalCopyNumberPosteriorData(shard, &inputs.sampleName, i)? {
                let v = composer.composeVariantContext(&d)?;
                composer.outputWriter().add(v).map_err(writerError)?;
            }
        }
        writer.close().map_err(writerError)
    }
    fn executeSegmentGermlineCNVCallsPythonScript(
        &self,
        args: &ParsedArguments,
        inputs: &Inputs,
        script: &Path,
        out: &Path,
    ) -> HtsResult<()> {
        let mut fields = vec![
            "--ploidy_calls_path".to_owned(),
            getCanonicalPath(Path::new(
                args.get(PLOIDY).expect("required ploidy directory"),
            ))?,
            "--model_shards".into(),
        ];
        for shard in &inputs.shards {
            fields.push(getCanonicalPath(&shard.model)?);
        }
        fields.push("--calls_shards".into());
        for shard in &inputs.shards {
            fields.push(getCanonicalPath(&shard.calls)?);
        }
        fields.extend([
            "--output_path".into(),
            getCanonicalPath(out)?,
            "--sample_index".into(),
            self.sampleIndex.to_string(),
        ]);
        for (arg, key) in [(INPUT_VCF, "--intervals_vcf"), (CLUSTER, "--clustered_vcf")] {
            if let Some(path) = args.get(arg) {
                fields.extend([key.into(), path.to_owned()]);
            }
        }
        if !PythonScriptExecutor::new(true)?.executeScript(
            script.to_str().ok_or("Invalid script path")?,
            &[],
            &fields,
        )? {
            return Err(user("Python return code was non-zero."));
        }
        Ok(())
    }
    fn generateSegmentsVCFFileFromAllShards(
        &self,
        args: &ParsedArguments,
        inputs: &Inputs,
        scratch: &Path,
        reference: Option<&mut ReferenceContext>,
    ) -> HtsResult<()> {
        let out = scratch.join("gcnv-segmented-calls");
        fs::create_dir(&out).map_err(user)?;
        let result = (|| {
            self.executeSegmentGermlineCNVCallsPythonScript(
                args,
                inputs,
                &scratch.join(SEGMENT_GERMLINE_CNV_CALLS_PYTHON_SCRIPT),
                &out,
            )?;
            let path = self.sampleDir(&out).join(COPY_NUMBER_SEGMENTS_FILE_NAME);
            if args.has(CLUSTER) {
                let segments = OverlappingIntegerCopyNumberSegmentCollection::fromFile(&path)?;
                self.writeSegments(
                    args,
                    inputs,
                    segments.getMetadata().getSampleName(),
                    segments.getRecords(),
                    reference,
                )
            } else {
                let segments = IntegerCopyNumberSegmentCollection::fromFile(&path)?;
                self.writeSegments(
                    args,
                    inputs,
                    segments.getMetadata().getSampleName(),
                    segments.getRecords(),
                    reference,
                )
            }
        })();
        // This tree belongs solely to the tmp directory allocated for this invocation.
        let _ = fs::remove_dir_all(out);
        result
    }
    fn writeSegments(
        &self,
        args: &ParsedArguments,
        inputs: &Inputs,
        sample: &str,
        records: &[IntegerCopyNumberSegment],
        reference: Option<&mut ReferenceContext>,
    ) -> HtsResult<()> {
        if sample != inputs.sampleName {
            return Err(internal("Sample name found in the header of copy-number segments file is different from the expected sample name."));
        }
        let mut writer = self.writer(args, inputs, SEGMENTS)?;
        let mut composer = GermlineCNVSegmentVariantComposer::new(
            writer.as_mut(),
            sample.to_owned(),
            self.refAutosomalCopyNumberState,
            self.allosomalContigSet.clone(),
            None,
            self.dupeQSThreshold,
            self.hetDelQSThreshold,
            self.homDelQSThreshold,
            self.siteFrequencyThreshold,
            args.get(CLUSTER).map(Path::new),
        )?
        .withCachedReference(reference);
        composer
            .composeVariantContextHeader(&inputs.sequenceDictionary, Self::defaultHeader(args)?)?;
        composer.writeAll(records)?;
        writer.close().map_err(writerError)
    }
    fn concatenateDenoisedCopyRatioFiles(
        &self,
        args: &ParsedArguments,
        inputs: Inputs,
    ) -> HtsResult<()> {
        let mut rows = Vec::with_capacity(
            inputs
                .shards
                .iter()
                .map(|s| s.intervals.getIntervals().len())
                .sum(),
        );
        for (i, s) in inputs.shards.into_iter().enumerate() {
            let means = NonLocatableDoubleCollection::fromFile(
                &self
                    .sampleDir(&s.calls)
                    .join(DENOISED_COPY_RATIO_MEAN_FILE_NAME),
            )?;
            if means.getMetadata().getSampleName() != inputs.sampleName {
                return Err(internal(format!(
                    "Unexpected sample name in denoised copy ratio file for shard {i}."
                )));
            }
            let intervals = s.intervals.intoIntervals();
            if means.size() != intervals.len() {
                return Err(internal(format!("The number of entries in denoised copy ratio file for shard {i} does not match the number of entries in the shard interval list.")));
            }
            rows.extend(
                intervals
                    .into_iter()
                    .zip(means.intoRecords())
                    .map(|(v, x)| LinearCopyRatio::new(v, x)),
            );
        }
        let metadata =
            SimpleSampleLocatableMetadata::new(&inputs.sampleName, inputs.sequenceDictionary)?;
        LinearCopyRatioCollection::new(metadata, rows)?
            .write(Path::new(args.get(RATIOS).expect("required ratios file")))
    }
    fn onTraversalSuccess(
        &self,
        args: &ParsedArguments,
        inputs: Inputs,
        reference: Option<&mut ReferenceContext>,
    ) -> HtsResult<()> {
        self.generateIntervalsVCFFileFromAllShards(args, &inputs)?;
        withGermlineScript(
            args.get("tmp-dir"),
            SEGMENT_GERMLINE_CNV_CALLS_PYTHON_SCRIPT,
            SOURCE,
            |scratch| self.generateSegmentsVCFFileFromAllShards(args, &inputs, scratch, reference),
        )?;
        self.concatenateDenoisedCopyRatioFiles(args, inputs)
    }
}

pub fn run_os(raw: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    const fn option(key: &'static str) -> Spec<'static> {
        Spec::new(key, "", false, false)
    }
    let mut opts = vec![
        Spec::new(CALLS, "", false, true).required(),
        Spec::new(MODEL, "", false, true).required(),
        option(PLOIDY).required(),
        option(INDEX).required(),
        option(AUTOSOMAL),
        Spec::new(ALLOSOMAL, "", false, true),
        option(INPUT_VCF),
        option(CLUSTER),
        option(INTERVALS).required(),
        option(SEGMENTS).required(),
        option(RATIOS).required(),
        option(HET_DEL),
        option(HOM_DEL),
        option(DUPE),
        option(FREQ),
        Spec::new("sequence-dictionary", "", false, false),
        option(crate::config_factory_native::GATK_CONFIG_FILE_OPTION),
    ];
    #[cfg(feature = "gkl-bgzf")]
    opts.push(option(
        crate::sharding_vcf_writer_native::MAX_VARIANTS_PER_SHARD,
    ));
    opts.extend(
        crate::variant_walker_base_native::OPTIONS
            .iter()
            .filter(|o| o.name != "variant")
            .copied(),
    );
    crate::queryname_sam::run_cli_with_usage(
        raw,
        &opts,
        crate::gkl_bgzf::Level::Launcher,
        Some(crate::main_program::ToolUsage::POSTPROCESS_GERMLINE_CNV_CALLS),
        PostprocessGermlineCNVCalls::fromArguments,
        |args, _, tool| tool.run(args),
    )
}
