//! Shared traversal for the somatic caller. Scoring consumes each padded
//! region in order so random draws occur between successive read batches.
use super::Mutect2;
use crate::{
    assembly_region_argument_collection::{double, integer, AssemblyRegionArgumentCollection},
    assembly_region_iterator::AssemblyRegionIterator,
    assembly_region_walker_context::ReadBackedAssemblyRegionWalkerContext,
    assembly_region_walker_native as walker,
    failure::{Failure, HtsResult},
    interval_utils::assembly::{getIntervalsWithFlanks, groupIntervalsByContig},
    m2_argument_collection::*,
    mutect2_engine::initializeSamples,
    mutect2_engine_native::{ActivityEvaluator, SomaticFeatures},
    push_to_pull_iterator_native::PushToPullIterator,
    read_walker_native::ReadsPathDataSource,
    reference_context_native::ReferenceContext,
    reference_input_argument_collection::ReferenceInputArgumentCollection,
    variant_walker_base_native::{enabled, writerError},
};
use ruhtsjdk::htsjdk::{
    io::IOPath,
    samtools::{SAMFileHeader, SAMRecord},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, CommandLineArgumentParser, ParsedArguments,
};
use std::{path::Path, rc::Rc, sync::Arc};

pub struct Traversal<'a> {
    pub header: &'a Arc<SAMFileHeader>,
    pub sampleNames: &'a [&'a str],
    pub mtac: &'a M2ArgumentCollection,
    pub regionArgs: &'a AssemblyRegionArgumentCollection,
    pub referencePath: &'a Path,
    pub indexDictionary: &'a ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary,
    pub forceCallFiltered: bool,
}
pub type RegionContext<'a> =
    ReadBackedAssemblyRegionWalkerContext<'a, SomaticFeatures, Rc<SAMRecord>>;
pub(super) fn specs() -> Vec<Spec<'static>> {
    let mut fields = crate::read_walker_native::ARGS
        .iter()
        .copied()
        .filter(|s| !matches!(s.name, "output" | "add-output-sam-program-record"))
        .collect::<Vec<_>>();
    for spec in &mut fields {
        if spec.name == "reference" {
            spec.required = true;
        }
    }
    fields.push(crate::read_walker_native::SEQUENCE_DICTIONARY);
    fields.extend([
        Spec::new(
            NORMAL_SAMPLE_LONG_NAME,
            NORMAL_SAMPLE_SHORT_NAME,
            false,
            true,
        ),
        Spec::new(
            PANEL_OF_NORMALS_LONG_NAME,
            PANEL_OF_NORMALS_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(GERMLINE_RESOURCE_LONG_NAME, "", false, false),
        Spec::new(
            INITIAL_TUMOR_LOG_10_ODDS_LONG_NAME,
            INITIAL_TUMOR_LOG_10_ODDS_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(
            MAX_POPULATION_AF_LONG_NAME,
            MAX_POPULATION_AF_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(
            DOWNSAMPLING_STRIDE_LONG_NAME,
            DOWNSAMPLING_STRIDE_SHORT_NAME,
            false,
            false,
        ),
        Spec::new("alleles", "", false, false),
        Spec::new(
            "force-call-filtered-alleles",
            "genotype-filtered-alleles",
            true,
            false,
        ),
    ]);
    for key in [
        "assembly-region-out",
        "max-reads-per-alignment-start",
        "min-assembly-region-size",
        "max-assembly-region-size",
        "assembly-region-padding",
        "active-probability-threshold",
        "max-prob-propagation-distance",
        "padding-around-indels",
        "padding-around-snps",
        "padding-around-strs",
        "max-extension-into-assembly-region-padding-legacy",
        MAX_SUSPICIOUS_READS_PER_ALIGNMENT_START_LONG_NAME,
        CALLABLE_DEPTH_LONG_NAME,
        PCR_SNV_QUAL_LONG_NAME,
        PCR_INDEL_QUAL_LONG_NAME,
        MULTIPLE_SUBSTITUTION_BASE_QUAL_CORRECTION,
    ] {
        fields.push(Spec::new(key, "", false, false));
    }
    for key in [
        "force-active",
        "enable-legacy-assembly-region-trimming",
        IGNORE_ITR_ARTIFACTS_LONG_NAME,
        GENOTYPE_PON_SITES_LONG_NAME,
        GENOTYPE_GERMLINE_SITES_LONG_NAME,
    ] {
        fields.push(Spec::new(key, "", true, false));
    }
    fields.extend([
        Spec::new(NORMAL_LOG_10_ODDS_LONG_NAME, "", false, false),
        Spec::new(
            EMISSION_LOD_LONG_NAME,
            EMISSION_LOG_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(DEFAULT_AF_LONG_NAME, DEFAULT_AF_SHORT_NAME, false, false),
        Spec::new(
            MINIMUM_ALLELE_FRACTION_LONG_NAME,
            MINIMUM_ALLELE_FRACTION_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(GENOTYPE_GERMLINE_SITES_FRACTION_LONG_NAME, "", false, false),
        Spec::new(
            TUMOR_SAMPLE_LONG_NAME,
            TUMOR_SAMPLE_SHORT_NAME,
            false,
            false,
        ),
        Spec::new(FLOW_M2_MODE_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_REF_DOWNSAMPLE_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_ALT_DOWNSAMPLE_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_TRAINING_NON_ARTIFACT_RATIO, "", false, false),
        Spec::new(PERMUTECT_TEST_DATASET_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_TRAINING_DATASET_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_TRAINING_TRUTH_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_TEST_TRUTH_LONG_NAME, "", false, false),
        Spec::new(PERMUTECT_DATASET_MODE_LONG_NAME, "", false, false),
        Spec::new(MITOCHONDRIA_MODE_LONG_NAME, "", true, false),
        Spec::new("annotation", "A", false, true),
        Spec::new("annotations-to-exclude", "AX", false, true),
        Spec::new("annotation-group", "G", false, true),
        Spec::new("disable-tool-default-annotations", "", true, false),
        Spec::new(INDEPENDENT_MATES_LONG_NAME, "", true, false),
        Spec::new("emit-ref-confidence", "ERC", false, false),
        Spec::new(LOD_BAND_LONG_NAME, LOD_BAND_SHORT_NAME, false, true),
    ]);
    fields
}
impl M2ArgumentCollection {
    pub(super) fn bindTraversalOptions(a: &ParsedArguments<'_>) -> HtsResult<Self> {
        use crate::reference_confidence_mode::ReferenceConfidenceMode as Mode;
        let mut m = Self::default();
        m.mitochondria = enabled(a, MITOCHONDRIA_MODE_LONG_NAME, false);
        let mut annotations = crate::gatk_annotation_plugin_native::annotationNamesWithDefaults(
            a,
            crate::mutect2_engine_native::getStandardMutect2AnnotationGroups(),
        )?;
        if m.mitochondria {
            // Apply mode defaults before binding user-supplied scalars, including explicit zero.
            m.initialLog10Odds = DEFAULT_MITO_INITIAL_LOG_10_ODDS;
            m.emissionLog10Odds = DEFAULT_MITO_EMISSION_LOD;
            m.afOfAllelesNotInGermlineResource = DEFAULT_AF_FOR_MITO_CALLING;
            let name = crate::gatk_annotation_registry::annotation::original_alignment::NAME;
            if !a.has("annotation")
                && !a.values("annotations-to-exclude").iter().any(|x| x == name)
                && !annotations.contains(&name)
            {
                annotations.push(name);
            }
        }
        m.somaticAnnotations = Some(annotations);
        m.emitReferenceConfidence = match a.get("emit-ref-confidence").unwrap_or("NONE") {
            "NONE" => Mode::NONE,
            "BP_RESOLUTION" => Mode::BP_RESOLUTION,
            "GVCF" => Mode::GVCF,
            v => {
                return Err(super::cli::badEnum(
                    "emit-ref-confidence",
                    v,
                    "ReferenceConfidenceMode",
                    "NONE, BP_RESOLUTION, GVCF",
                ))
            }
        };
        let bands = a.values(LOD_BAND_LONG_NAME);
        if !bands.is_empty() {
            m.GVCFGQBands = bands
                .iter()
                .map(|v| {
                    v.parse::<f64>().map_err(|_| {
                        Failure(
                            1,
                            format!("Argument {LOD_BAND_LONG_NAME} has a bad value: {v}"),
                        )
                    })
                })
                .collect::<HtsResult<_>>()?;
        }
        m.normalSamples = a.values(NORMAL_SAMPLE_LONG_NAME).to_vec();
        m.f1r2TarGz = a
            .get(F1R2_TAR_GZ_NAME)
            .filter(|v| *v != "null")
            .map(std::path::PathBuf::from);
        let resource = |key: &str| a.get(key).filter(|&s| s != "null").map(str::to_owned);
        // Retain the deprecated argument for compatibility. Non-normal
        // samples are selected from the input header in initializeSamples.
        m.tumorSample = resource(TUMOR_SAMPLE_LONG_NAME);
        m.maxPermutectRefCount = integer(
            a,
            PERMUTECT_REF_DOWNSAMPLE_LONG_NAME,
            m.maxPermutectRefCount,
        )?;
        m.maxPermutectAltCount = integer(
            a,
            PERMUTECT_ALT_DOWNSAMPLE_LONG_NAME,
            m.maxPermutectAltCount,
        )?;
        m.permutectNonArtifactRatio = integer(
            a,
            PERMUTECT_TRAINING_NON_ARTIFACT_RATIO,
            m.permutectNonArtifactRatio,
        )?;
        m.permutectTestDataset = resource(PERMUTECT_TEST_DATASET_LONG_NAME).map(Into::into);
        m.permutectTrainingDataset = resource(PERMUTECT_TRAINING_DATASET_LONG_NAME).map(Into::into);
        m.permutectTrainingTruth = resource(PERMUTECT_TRAINING_TRUTH_LONG_NAME);
        m.permutectTestTruth = resource(PERMUTECT_TEST_TRUTH_LONG_NAME);
        m.permutectDatasetMode = match a
            .get(PERMUTECT_DATASET_MODE_LONG_NAME)
            .unwrap_or("ILLUMINA")
        {
            "ILLUMINA" => PermutectDatasetMode::ILLUMINA,
            "ULTIMA" => PermutectDatasetMode::ULTIMA,
            v => {
                return Err(super::cli::badEnum(
                    PERMUTECT_DATASET_MODE_LONG_NAME,
                    v,
                    "PermutectDatasetMode",
                    "ILLUMINA, ULTIMA",
                ))
            }
        };
        m.flowMode = match a.get(FLOW_M2_MODE_LONG_NAME).unwrap_or("NONE") {
            "NONE" => FlowMode::NONE,
            "STANDARD" => FlowMode::STANDARD,
            "ADVANCED" => FlowMode::ADVANCED,
            v => {
                return Err(super::cli::badEnum(
                    FLOW_M2_MODE_LONG_NAME,
                    v,
                    "FlowMode",
                    "NONE, STANDARD, ADVANCED",
                ))
            }
        };
        m.pon = resource(PANEL_OF_NORMALS_LONG_NAME);
        m.germlineResource = resource(GERMLINE_RESOURCE_LONG_NAME);
        m.initialLog10Odds = double(a, INITIAL_TUMOR_LOG_10_ODDS_LONG_NAME, m.initialLog10Odds)?;
        m.maxPopulationAlleleFrequency = double(
            a,
            MAX_POPULATION_AF_LONG_NAME,
            m.maxPopulationAlleleFrequency,
        )?;
        m.downsamplingStride = integer(a, DOWNSAMPLING_STRIDE_LONG_NAME, m.downsamplingStride)?;
        m.callableDepth = integer(a, CALLABLE_DEPTH_LONG_NAME, m.callableDepth)?;
        m.maxSuspiciousReadsPerAlignmentStart = integer(
            a,
            MAX_SUSPICIOUS_READS_PER_ALIGNMENT_START_LONG_NAME,
            m.maxSuspiciousReadsPerAlignmentStart,
        )?;
        m.pcrSnvQual = integer(a, PCR_SNV_QUAL_LONG_NAME, m.pcrSnvQual)?;
        m.pcrIndelQual = integer(a, PCR_INDEL_QUAL_LONG_NAME, m.pcrIndelQual)?;
        m.activeRegionMultipleSubstitutionBaseQualCorrection = integer(
            a,
            MULTIPLE_SUBSTITUTION_BASE_QUAL_CORRECTION,
            m.activeRegionMultipleSubstitutionBaseQualCorrection,
        )?;
        m.dontClipITRArtifacts = enabled(a, IGNORE_ITR_ARTIFACTS_LONG_NAME, false);
        m.genotypePonSites = enabled(a, GENOTYPE_PON_SITES_LONG_NAME, false);
        m.genotypeGermlineSites = enabled(a, GENOTYPE_GERMLINE_SITES_LONG_NAME, false);
        m.normalLog10Odds = double(a, NORMAL_LOG_10_ODDS_LONG_NAME, m.normalLog10Odds)?;
        m.emissionLog10Odds = double(a, EMISSION_LOD_LONG_NAME, m.emissionLog10Odds)?;
        m.afOfAllelesNotInGermlineResource =
            double(a, DEFAULT_AF_LONG_NAME, m.afOfAllelesNotInGermlineResource)?;
        m.minAF = double(a, MINIMUM_ALLELE_FRACTION_LONG_NAME, m.minAF)?;
        m.genotypeGermlineSitesFraction = double(
            a,
            GENOTYPE_GERMLINE_SITES_FRACTION_LONG_NAME,
            m.genotypeGermlineSitesFraction,
        )?;
        m.independentMates = enabled(a, INDEPENDENT_MATES_LONG_NAME, false);
        Ok(m)
    }
}

/// Visit somatic assembly regions. This is the file traversal layer. Its
/// caller owns the output writer and the final callable-sites table.
pub fn traverse(
    raw: &[String],
    mut apply: impl FnMut(&Traversal<'_>, &mut RegionContext<'_>, bool) -> HtsResult<()>,
    success: impl FnOnce(&ActivityEvaluator<'_>) -> HtsResult<()>,
) -> HtsResult<()> {
    let fields = specs();
    let args = CommandLineArgumentParser::new(&fields)
        .parseArgumentsWithPlugins(raw, |_| Ok(()))
        .map_err(|e| Failure(1, e.message))?;
    drive(
        &args,
        |_| Ok(()),
        |_, input, ctx, active| apply(input, ctx, active),
        |_, eval| success(eval),
        |_| Ok(()),
    )
}

pub(super) fn drive<S>(
    args: &ParsedArguments<'_>,
    begin: impl FnOnce(&Traversal<'_>) -> HtsResult<S>,
    mut apply: impl FnMut(&mut S, &Traversal<'_>, &mut RegionContext<'_>, bool) -> HtsResult<()>,
    success: impl FnOnce(&S, &ActivityEvaluator<'_>) -> HtsResult<()>,
    close: impl FnOnce(S) -> HtsResult<()>,
) -> HtsResult<()> {
    let regionArgs = AssemblyRegionArgumentCollection::fromArguments(args)?;
    let mut mtac = M2ArgumentCollection::bindTraversalOptions(&args)?;
    let referenceInput=crate::required_reference_input_argument_collection::RequiredReferenceInputArgumentCollection::new(args.get("reference"))?;
    let referencePath = referenceInput
        .getReferenceSpecifier()
        .ok_or_else(|| Failure(1, "Missing reference".into()))?
        .toPath()
        .map_err(crate::gatk_path::inputPathFailure)?;
    let verbosity = crate::logging_utils::bindVerbosity(args.get("verbosity"))?;
    crate::logging_utils::withBoundVerbosity(verbosity, || {
        let _inflater = rupicard_core::helpers::hts_records::native_inflater(
            args.get("use-jdk-inflater") == Some("true"),
        ).map_err(|err| crate::failure::Failure(3, err.to_string()))?;
        crate::queryname_sam::withCommandLineStartup(
            &args,
            crate::gkl_bgzf::Level::Launcher,
            None,
            |_temp| {
                let master = crate::gatk_tool_native::load_master_for_reads(&args)?;
                let referenceDictionary =
                    crate::gatk_tool_native::with_reference_dictionary(referencePath, |d| {
                        Ok(d.clone())
                    })?;
                let mut reads = ReadsPathDataSource::open(&args, Some(referencePath), false)?;
                let called = (|| {
                    let header = reads.getSharedHeader();
                    let dictionary = header.getSequenceDictionary();
                    // Start the optional trace before resolving sample names, as in AssemblyRegionWalker.
                    let mut out = args
                        .get("assembly-region-out")
                        .map(|name| std::fs::File::create(name).map_err(writerError))
                        .transpose()?;
                    if let Some(o) = &mut out {
                        walker::initializeAssemblyRegionOutputStreams(o).map_err(writerError)?;
                    }
                    let selected = initializeSamples(&header, &mut mtac)?;
                    let forceCallFiltered = enabled(&args, "force-call-filtered-alleles", false);
                    let mut features = SomaticFeatures::new(
                        &mtac,
                        &selected.samplesList,
                        args.get("alleles").filter(|&s| s != "null"),
                        forceCallFiltered,
                    )?;
                    let walked = (|| {
                        if !enabled(&args, "disable-sequence-dictionary-validation", false) {
                            let dictionaries = features.sequenceDictionaries()?;
                            let sequences = dictionaries
                                .iter()
                                .map(crate::gatk_tool_native::sequences)
                                .collect::<HtsResult<Vec<_>>>()?;
                            let featureSequences =
                                sequences.iter().map(Vec::as_slice).collect::<Vec<_>>();
                            crate::gatk_tool_native::InputHeaders::for_reads(
                                master.as_ref(),
                                Some(crate::gatk_tool_native::sequences(&referenceDictionary)?),
                                dictionary,
                                reads.has_cram,
                            )?
                            .validate_sequence_dictionaries(None, &featureSequences)?;
                        }
                        let intervals = if !args.values("intervals").is_empty()
                            || !args.values("exclude-intervals").is_empty()
                        {
                            let input = args
                                .values("intervals")
                                .iter()
                                .map(String::as_str)
                                .collect::<Vec<_>>();
                            crate::required_interval_argument_collection::resolveIntervals(
                                &input,
                                &args,
                                master.as_ref().unwrap_or(&referenceDictionary),
                            )?
                        } else {
                            crate::genome_loc_sorted_set_native::createSetFromSequenceDictionary(
                                dictionary,
                            )?
                        };
                        let inputs = Traversal {
                            header: &header,
                            sampleNames: &selected.samplesList,
                            mtac: &mtac,
                            regionArgs: &regionArgs,
                            referencePath,
                            indexDictionary: master.as_ref().unwrap_or(&referenceDictionary),
                            forceCallFiltered,
                        };
                        let tool = Mutect2 {
                            mtac: &mtac,
                            maxReadsPerAlignmentStart: regionArgs.maxReadsPerAlignmentStart,
                            usePileupDetection: false,
                        };
                        let mut filters = tool.makeReadFilter(&args, dictionary)?;
                        let orientation=crate::collect_f1r2_counts_argument_collection::CollectF1R2CountsArgumentCollection::new(args)?;
                        if let Some(path) = mtac.f1r2TarGz.as_deref() {
                            features.counts =
                                Some(crate::f1r2_counts_collector_native::TumorCounts::new(
                                    path,
                                    inputs.sampleNames,
                                    &mtac,
                                    orientation,
                                )?);
                        }
                        let mut output = begin(&inputs)?;
                        let result = (|| {
                            let mut eval = ActivityEvaluator::new(&mtac);
                            for group in groupIntervalsByContig(&intervals) {
                                let spans = getIntervalsWithFlanks(group, 0, dictionary)?;
                                let padded = getIntervalsWithFlanks(
                                    group,
                                    regionArgs.assemblyRegionPadding,
                                    dictionary,
                                )?;
                                let input = walker::readsForShard(&mut reads, &header, &padded)?;
                                let mut reference = ReferenceContext::new(referencePath)?;
                                let mut post = tool.makePostReadFilterTransformer(referencePath)?;
                                let shard = (|| {
                                    let transformed = input.filter_map(|record| {
                                        let mut read = match record {
                                            Ok(r) => r,
                                            Err(e) => return Some(Err(e)),
                                        };
                                        match filters.test(&read) {
                                            Ok(true) => {}
                                            Ok(false) => return None,
                                            Err(e) => return Some(Err(e)),
                                        }
                                        if let Some(t) = &mut post {
                                            if let Err(e) = t.apply(&mut read) {
                                                return Some(Err(e));
                                            }
                                        }
                                        Some(Ok(Rc::new(read)))
                                    });
                                    let sampler = tool.createDownsampler()?;
                                    let mut pull =
                                        PushToPullIterator::new(transformed, sampler, &mut ())?;
                                    let sampled = std::iter::from_fn(move || {
                                        pull.hasNext().then(|| pull.next(&mut ()))
                                    });
                                    let mut regions = AssemblyRegionIterator::fromSharedReads(
                                        &spans,
                                        sampled,
                                        header.clone(),
                                        Some(&mut reference),
                                        Some(&mut features),
                                        &mut eval,
                                        &regionArgs,
                                        tool.shouldTrackPileupsForAssemblyRegions(),
                                    )?;
                                    while regions.hasNext() {
                                        let mut ctx = regions.nextContext()?;
                                        let region = ctx.getAssemblyRegion();
                                        let active = region.isActive() || regionArgs.forceActive;
                                        if let Some(o) = &mut out {
                                            walker::writeAssemblyRegion(
                                                o,
                                                region.getSpan(),
                                                active,
                                            )
                                            .map_err(writerError)?;
                                        }
                                        apply(&mut output, &inputs, &mut ctx, active)?;
                                    }
                                    Ok(())
                                })();
                                let closed = post.map_or(Ok(()), |transformer| transformer.close());
                                shard.and(closed).and(reference.close())?;
                            }
                            success(&output, &eval)?;
                            if let Some(counts) = features.counts.take() {
                                counts.finish()?;
                            }
                            Ok(())
                        })();
                        result.and(close(output))
                    })();
                    walked.and(features.close())
                })();
                called.and(reads.close())
            },
        )
    })
}
