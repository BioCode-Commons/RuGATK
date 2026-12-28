//! Configuration and calling state common to HaplotypeCaller and its Spark driver.
#![allow(non_snake_case)]
use crate::{
    assembly_region_argument_collection::AssemblyRegionArgumentCollection,
    failure::{Failure, HtsResult},
    genotype_gvcfs_native::genotypingMath,
    haplotype_caller_engine_native::{
        self as hc, ActiveGenotypers, ActiveRegionEvaluationGenotyper, HaplotypeCallerActivityEvaluator,
        InitializationArguments, PloidyRegions,
    },
    reference_confidence_mode::ReferenceConfidenceMode,
    reference_confidence_model::native::RefVsAnyModel,
};
use ruhtsjdk::htsjdk::samtools::SAMFileHeader;

#[path = "../HaplotypeCallerArgumentCollection/native.rs"]
pub(crate) mod caller_arguments;
#[path = "../HaplotypeCallerEngine/call_region.rs"]
pub(crate) mod call_region;
#[path = "../HaplotypeCallerGenotypingEngine/assign.rs"]
mod assign;

use caller_arguments::HaplotypeCallerArgumentCollection;

pub(crate) struct CallerConfiguration<'a> {
    pub(crate) readsHeader: &'a SAMFileHeader,
    pub(crate) assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
    pub(crate) args: InitializationArguments,
    pub(crate) annotationPlan: assign::AnnotationPlan,
    pub(crate) ploidyRegions: PloidyRegions,
    pub(crate) hcArgs: &'a HaplotypeCallerArgumentCollection,
    pub(crate) samples: Vec<&'a str>,
    pub(crate) sampleNameToUse: Option<&'a str>,
    // None disables downsampling. A present file can override every
    // sample to zero while still requiring the original annotation path.
    sampleContamination: Option<Vec<f64>>,
}

impl<'a> CallerConfiguration<'a> {
    pub(crate) fn new(
        readsHeader: &'a SAMFileHeader,
        assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
        hcArgs: &'a HaplotypeCallerArgumentCollection,
        mode: &str,
        annotations: &[&'static str],
        wrapTaskErrors: bool,
        unsupportedAnnotation: impl Fn(&str) -> Failure,
    ) -> HtsResult<Self> {
        Self::newWithContamination(
            readsHeader, assemblyRegionArgs, hcArgs, mode, annotations, wrapTaskErrors,
            0.0, None, unsupportedAnnotation,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn newWithContamination(
        readsHeader: &'a SAMFileHeader,
        assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
        hcArgs: &'a HaplotypeCallerArgumentCollection,
        mode: &str,
        annotations: &[&'static str],
        wrapTaskErrors: bool,
        fraction: f64,
        contaminationFile: Option<&std::path::Path>,
        unsupportedAnnotation: impl Fn(&str) -> Failure,
    ) -> HtsResult<Self> {
        Self::newWithOutputs(
            readsHeader, assemblyRegionArgs, hcArgs, mode, annotations, wrapTaskErrors,
            fraction, contaminationFile, || Ok(()), unsupportedAnnotation,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn newWithOutputs(
        readsHeader: &'a SAMFileHeader,
        assemblyRegionArgs: &'a AssemblyRegionArgumentCollection,
        hcArgs: &'a HaplotypeCallerArgumentCollection,
        mode: &str,
        annotations: &[&'static str],
        wrapTaskErrors: bool,
        fraction: f64,
        contaminationFile: Option<&std::path::Path>,
        afterAligner: impl FnOnce() -> HtsResult<()>,
        unsupportedAnnotation: impl Fn(&str) -> Failure,
    ) -> HtsResult<Self> {
        // HC constructs the aligner before validating sample arguments.
        // The strict pass first creates it inside an evaluator task. Only
        // the standalone Spark driver unwraps that task's UserException.
        if !hcArgs.smithWatermanImplementation.supported() {
            let message = crate::smith_waterman::Implementation::HARDWARE_ERROR;
            return Err(if wrapTaskErrors {
                Failure(3, format!("org.broadinstitute.hellbender.exceptions.UserException$HardwareFeatureException: {message}"))
            } else {
                Failure(2, message.to_owned())
            });
        }
        afterAligner()?;
        let mode = match mode {
            "NONE" => ReferenceConfidenceMode::NONE,
            "GVCF" => ReferenceConfidenceMode::GVCF,
            "BP_RESOLUTION" => ReferenceConfidenceMode::BP_RESOLUTION,
            _ => return Err(Failure(69, "Unsupported reference confidence mode".into())),
        };
        let mut args = InitializationArguments {
            samplePloidy: hcArgs.samplePloidy,
            standardConfidenceForCalling: hcArgs.standardConfidenceForCalling,
            annotateAllSitesWithPLs: hcArgs.annotateAllSitesWithPLs,
            doNotRunPhysicalPhasing: hcArgs.doNotRunPhysicalPhasing,
            dontGenotype: hcArgs.dontGenotype,
            emitReferenceConfidence: mode,
            floorBlocks: hcArgs.floorBlocks,
            baseQualityScoreThreshold: hcArgs.baseQualityScoreThreshold,
        };
        // Every evaluator and caller sees the same immutable, local BED
        // input. The dictionary must be the one on the reads, not the FASTA.
        let taskError = |error: Failure| {
            if wrapTaskErrors && error.0 == 2 {
                Failure(3, format!("org.broadinstitute.hellbender.exceptions.UserException: {}", error.1))
            } else {
                error
            }
        };
        let ploidyRegions = hcArgs.loadPloidyRegions(readsHeader.getSequenceDictionary())
            .map_err(taskError)?;
        let selection = hc::initializeSamples(readsHeader, hcArgs.sampleNameToUse.as_deref())?;
        let samples = selection.samplesList;
        let sampleNameToUse = selection.sampleNameToUse;
        let sampleContamination = if contaminationFile.is_none() && !(fraction > 0.0) {
            args.validateAndInitializeArgs(samples.len(), None::<fn() -> HtsResult<()>>, |_| {})?;
            None
        } else {
            let map = args.validateAndInitializeArgsWithContamination(
                &samples, fraction, contaminationFile,
                |message| {
                    if infoEnabled() {
                        eprintln!("INFO HaplotypeCallerEngine - {message}");
                    }
                },
            ).map_err(taskError)?;
            // Resolve the immutable sample map once, preserving sample-list
            // order even when the file lists the same samples differently.
            map.isSampleContaminationPresent().then(|| {
                samples.iter().map(|name| map.getSampleContamination(name))
                    .collect::<HtsResult<Vec<_>>>()
            }).transpose()?
        };
        if args.samplePloidy <= 0 || ploidyRegions.allCustomPloidies().iter().any(|&p| p <= 0) {
            return Err(Failure(3, "java.lang.IllegalArgumentException: does not support negative ploidy".into()));
        }
        if samples.is_empty() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: samples cannot be empty".into()));
        }
        let size = hcArgs.indelSizeToEliminateInRefModel;
        if size < 0 {
            return Err(Failure(3, format!("java.lang.IllegalArgumentException: indelInformativeDepthIndelSize must be >= 1 but got {size}")));
        }
        // HaplotypeCallerEngine.initialize checks VCF-mode AS annotations
        // after initializing its genotypers and reference-confidence model.
        let annotationPlan = assign::AnnotationPlan::fromResolved(
            annotations,
            args.emitReferenceConfidence(),
            unsupportedAnnotation,
        ).map_err(taskError)?;
        Ok(Self {
            readsHeader, assemblyRegionArgs, args, annotationPlan, ploidyRegions, hcArgs,
            samples, sampleNameToUse, sampleContamination,
        })
    }

    pub(crate) fn activeGenotypers(&self) -> HtsResult<ActiveGenotypers<ActiveRegionEvaluationGenotyper>> {
        self.args.initializeActiveRegionEvaluationGenotyperEngine(
            &self.ploidyRegions,
            |arg| ActiveRegionEvaluationGenotyper::new(
                &arg, self.hcArgs.snpHeterozygosity, self.hcArgs.heterozygosityStandardDeviation,
                self.hcArgs.indelHeterozygosity, self.hcArgs.maxAlternateAlleles,
                self.hcArgs.annotateDiscovered, genotypingMath(),
            ).map(|engine| engine.withGenotypeAssignment(
                self.hcArgs.genotypeAssignmentMethod, self.hcArgs.usePosteriorProbabilitiesToCalculateQual,
            )),
        )
    }

    pub(crate) fn evaluator<'g>(
        &'g self,
        genotypers: &'g mut ActiveGenotypers<ActiveRegionEvaluationGenotyper>,
        referenceConfidenceModel: &'g mut RefVsAnyModel,
        warn: &'g mut dyn FnMut(&str),
    ) -> HaplotypeCallerActivityEvaluator<'g> {
        HaplotypeCallerActivityEvaluator {
            genotypers,
            ploidyRegions: &self.ploidyRegions,
            referenceConfidenceModel,
            assumedSingleSample: (self.samples.len() == 1).then(|| self.samples[0]),
            minBaseQualityScore: self.hcArgs.assemblyArgs.minBaseQualityScore,
            activeRegionAltMultiplier: self.hcArgs.activeRegionAltMultiplier,
            warn,
        }
    }
}

pub(crate) fn makeVariantAnnotations(
    args: &rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments,
    referenceConfidence: bool,
) -> HtsResult<Vec<&'static str>> {
    let enabled = args.values("annotation");
    let disabled = args.values("annotations-to-exclude");
    let groups = args.values("annotation-group");
    let defaults = hc::getStandardHaplotypeCallerAnnotationGroups();
    crate::gatk_annotation_plugin_native::validateWithDefaults(enabled, disabled, groups, defaults)?;
    let useDefaults = args.get("disable-tool-default-annotations") != Some("true");
    let all = args.get("enable-all-annotations") == Some("true");
    let mut annotations = Vec::new();
    for &(name, memberships) in crate::gatk_annotation_registry::ANNOTATIONS {
        if referenceConfidence && matches!(name, "ChromosomeCounts" | "FisherStrand" |
            "StrandOddsRatio" | "QualByDepth") {
            continue;
        }
        let default = defaults.iter().any(|g| memberships.contains(g));
        let selected = (all || enabled.iter().any(|n| n == name)
            || groups.iter().any(|g| memberships.contains(&g.as_str()))
            || useDefaults && default)
            && !disabled.iter().any(|n| n == name);
        if selected { annotations.push(name); }
    }
    if referenceConfidence && !annotations.contains(&"StrandBiasBySample") {
        annotations.push("StrandBiasBySample");
    }
    Ok(annotations)
}

#[path = "native_cli.rs"]
mod native_cli;
#[path = "native_input.rs"]
mod native_input;
#[path = "native_features.rs"]
pub(crate) mod native_features;
#[path = "native_output.rs"]
mod native_output;

pub(crate) use native_cli::run_os;
use crate::{
    allele_likelihood_writer_native::createAlleleLikelihoodWriter,
    assembly_region_walker_native as walker,
    command_line_program_native::{infoEnabled, warnEnabled},
    haplotype_bam_writer_native::HaplotypeBAMWriter,
    reference_context_native::ReferenceContext,
    sam_file_destination_native::{createBamWriter, SAMFileDestination},
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;
use std::{cell::RefCell, fs::File, io::BufWriter};

/// AssemblyRegionWalker opens the IGV stream during onStartup, after
/// validating shards but before constructing the HC engine or output VCF.
fn initializeAssemblyRegionOutputStreams(
    args: &ParsedArguments<'_>,
) -> HtsResult<Option<BufWriter<File>>> {
    let Some(path) = args.get("assembly-region-out").filter(|p| *p != "null") else {
        return Ok(None);
    };
    let file = File::create(path).map_err(|e| {
        let error = e.to_string();
        let reason = error.split(" (os error ").next().unwrap_or(&error);
        Failure(2, format!("Couldn't write file {path} because Error writing assembly regions to output file with exception {path} ({reason})"))
    })?;
    if infoEnabled() {
        eprintln!("INFO HaplotypeCaller - Writing assembly regions to {path}");
    }
    let mut stream = BufWriter::new(file);
    // Java PrintStream suppresses I/O errors after a successful open.
    let _ = walker::initializeAssemblyRegionOutputStreams(&mut stream);
    Ok(Some(stream))
}

fn warnForMnps(bound: &native_cli::Arguments<'_>) {
    if bound.mode == "GVCF" && bound.hcArgs.maxMnpDistance > 0 && warnEnabled() {
        for message in [
            "*************************************************************************",
            "* MNP support enabled in GVCF mode.                                     *",
            "* Generated GVCFs that contain MNPs can only be genotyped individually. *",
            "* Multi-sample calling from MNP-enabled GVCFs is unsupported.           *",
            "*************************************************************************",
        ] {
            eprintln!("WARN HaplotypeCaller - {message}");
        }
    }
}


type BamOutput = HaplotypeBAMWriter<SAMFileDestination>;

fn run_native(args: &ParsedArguments<'_>, mut bound: native_cli::Arguments<'_>) -> HtsResult<()> {
    let filters = bound.readFilters.take().ok_or("HaplotypeCaller read filters not resolved")?;
    let master = native_input::masterDictionary(args)?;
    let path = native_input::referencePath(args)?;
    let mut reference = path.as_deref().map(ReferenceContext::new).transpose()?;
    let result = (|| -> HtsResult<()> {
        let reads = native_input::initializeReads(args, path.as_deref())?;
        let traversal = (|| -> HtsResult<()> {
            let (ploidyIndex, mut overlaps, mut features) =
                native_input::initializeFeatures(args, &bound)?;
            let status = traverse(
                args, &bound, &reads, path.as_deref(), reference.as_mut(), master.as_ref(), ploidyIndex,
                &mut overlaps, &mut features, filters,
            );
            status.and(overlaps.close()).and(features.close())
        })();
        traversal.and(reads.close())
    })();
    match reference {
        Some(reader) => result.and(reader.close()),
        None => result,
    }
}

#[allow(clippy::too_many_arguments)]
fn traverse(
    args: &ParsedArguments<'_>,
    bound: &native_cli::Arguments<'_>,
    reads: &native_input::Reads<'_>,
    path: Option<&std::path::Path>,
    reference: Option<&mut ReferenceContext>,
    master: Option<&ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>,
    ploidyIndex: Option<&ruhtsjdk::htsjdk::io::HtsPath>,
    overlaps: &mut native_features::CallerOverlaps,
    features: &mut hc::HaplotypeCallerFeatures,
    filters: native_input::ReadFilters<'_>,
) -> HtsResult<()> {
    let header = reads.getHeader();
    let shards = reads.onStartup(
        args, reference.as_deref().map(ReferenceContext::getSequenceDictionary).transpose()?,
        &bound.assemblyRegionArgs,
        ploidyIndex, overlaps, features, master,
    )?;
    let mut regions = initializeAssemblyRegionOutputStreams(args)?;
    warnForMnps(bound);
    overlaps.initializeOverlapAnnotator()?;

    // HaplotypeCaller.getReferenceReader opens a second reader.
    // Discovery and padded assembly use different reference windows.
    // An explicitly cleared reference still satisfies the required scalar.
    // GATKTool opens the reads, checks their dictionaries and initializes
    // the assembly output before HC first dereferences the reference path.
    let (Some(path), Some(reference)) = (path, reference) else {
        return Err(Failure(3, concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"org.broadinstitute.hellbender.engine.GATKPath.toPath()\" because \"fasta\" is null"
        ).into()));
    };
    let mut assemblyReference = ReferenceContext::new(path)?;
    {
        let mut assemblyDebugOutStream = None;
        let config = CallerConfiguration::newWithOutputs(
            &header, &bound.assemblyRegionArgs, &bound.hcArgs,
            bound.mode, &bound.annotations, false,
            bound.contaminationFraction, bound.contaminationFile.as_deref(),
            || {
                if let Some(path) = bound.assemblyStateOutput.as_deref() {
                    assemblyDebugOutStream = Some(hc::AssemblyDebugOutStream::open(path, &header)?);
                }
                Ok(())
            },
            |name| Failure(69, format!("Unsupported HaplotypeCaller annotation {name}")),
        )?;
        let mut genotypers = config.activeGenotypers()?;
        // The engine owns these destinations only after its constructor
        // succeeds. An initialization error abandons the pending outputs.
        let mut bam = createBamWriter(args, bound.bamWriterType, &header)?;
        let mut alleleLikelihoodWriter = createAlleleLikelihoodWriter(args)?;
        let setup = call_region::CallerSetup::newWithHistogram(
            &config, args.get("haplotype-debug-histogram-output").filter(|v| *v != "null"),
        )?;
        let mut assembledEventMapVariants =
            native_output::openAssembledEventMapVariants(args, bound, &config, overlaps)?;
        let mut model = RefVsAnyModel::new(config.hcArgs.refModelDelQual, false);
        let mut warn = |message: &str| {
            if warnEnabled() {
                eprintln!("WARN HaplotypeCallerEngine - {message}");
            }
        };
        let mut evaluator = hc::HaplotypeCallerFeatureEvaluator {
            activity: config.evaluator(&mut genotypers, &mut model, &mut warn),
            forceCallFiltered: bound.forceCallFiltered,
        };
        let mut caller = call_region::PartitionCaller::newWithResultsFile(
            &config, &setup, bound.pairHmmResultsFile.as_deref(), || Ok(&mut assemblyReference),
        )?;
        // One local JVM shares its random stream between the
        // downsampler and caller, including across contig boundaries.
        let random = RefCell::new(crate::utils::newRandomGenerator());
        let transform = args.get("transform-dragen-mapping-quality") == Some("true");
        // Avoid a feature lookup at every locus when no such track is bound.
        // Comparison resources are queried separately, only on actual calls.
        let hasFeatureTracks = bound.alleles.is_some() || features.supportVariantsPresent();
        let (result, closed) = native_output::withWriter(args, bound, &config, overlaps, |writer, overlaps| {
            shards.traverse(args, &header, filters, transform, |intervals, stream| {
                walker::processReadShard(
                    intervals, stream, &header, Some(&mut *reference),
                    hasFeatureTracks.then_some(&mut *features), &mut evaluator,
                    &bound.assemblyRegionArgs, false, walker::nonRandomDownsamplingMode(),
                    &random,
                    |region| {
                        if let Some(out) = &mut regions {
                            let _ = walker::writeAssemblyRegion(
                                out, region.getSpan(), region.isActive(),
                            );
                        }
                        Ok(())
                    },
                    |region, _, featureContext| {
                        let variants = caller.callLocalRegion(
                            region, &mut *random.borrow_mut(), featureContext,
                            bound.forceCallFiltered, bound.numRefIfMissing,
                            (!overlaps.isEmpty()).then_some(&mut *overlaps), bam.as_mut(),
                            alleleLikelihoodWriter.as_mut(), assemblyDebugOutStream.as_mut(),
                            assembledEventMapVariants.as_deref_mut(),
                        )?;
                        for vc in variants {
                            writer.add(vc)?;
                        }
                        Ok(())
                    },
                    |_| {},
                )
            })
        });
        // HaplotypeCaller.closeTool closes the main VCF first. Shutdown
        // then stops at the first failed close, even on a failed traversal.
        let closed = closed.and_then(|_| caller.shutdown(bam, assembledEventMapVariants));
        let shutdown = closed
            .and_then(|_| assemblyReference.close())
            .and_then(|_| assemblyDebugOutStream.map_or(Ok(()), hc::AssemblyDebugOutStream::close))
            .and_then(|_| setup.printDebugHistograms());
        result.and(shutdown)
    }
}
