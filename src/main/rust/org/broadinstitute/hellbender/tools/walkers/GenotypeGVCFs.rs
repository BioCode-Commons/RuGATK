//! Traversal intervals and per-locus output of GenotypeGVCFs.
#![allow(non_snake_case)]

use crate::failure::HtsResult;

#[cfg(feature = "jvm-free")]
pub use crate::genotype_gvcfs_native::run;

#[cfg(feature = "jvm-free")]
pub(crate) mod traversal {
    use crate::{
        failure::{Failure, HtsResult},
        joint_arguments::JointArguments,
        simple_interval::SimpleInterval,
    };
    use ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary;

    // The output filter keeps the original list. Only allocate another
    // vector when traversal spans gaps between user intervals.
    pub(crate) fn transformTraversalIntervals(
        intervals: &[SimpleInterval], mergeInputIntervals: bool,
    ) -> HtsResult<Option<Vec<SimpleInterval>>> {
        mergeInputIntervals.then(|| JointArguments::spanning_intervals(intervals)).transpose()
    }

    pub(crate) fn initializeForceOutputIntervals(
        dictionary: Option<SAMSequenceDictionary>, forced: &[String], includeNonVariants: bool,
    ) -> HtsResult<(SAMSequenceDictionary, Option<Vec<SimpleInterval>>)> {
        if includeNonVariants && !forced.is_empty() {
            let message = concat!(
                "Force output (--force-output-intervals) is incompatible with including non-variants ",
                "(--include-non-variant-sites and --all-sites).  Use the latter to force genotyping at all sites ",
                "and the former to force genotyping only at given sites.In both cases, variant sites are genotyped as usual."
            );
            return Err(Failure(1, format!("Illegal argument value: {message}")));
        }
        // onTraversalStart constructs GenomeLocParser for the driving source
        // even with no force-output file. Never substitute the FASTA here.
        let dictionary = dictionary.ok_or_else(|| Failure(1, "Failed to load reference dictionary".into()))?;
        if forced.is_empty() {
            return Ok((dictionary, None));
        }
        // Force output uses UNION, ALL and zero padding, independently of -L.
        let specs = forced.iter().map(String::as_str).collect::<Vec<_>>();
        let intervals = crate::required_interval_argument_collection::resolveIntervals(
            &specs, &Default::default(), &dictionary,
        )?;
        // A supplied file with zero records still switches to locus traversal.
        Ok((dictionary, Some(intervals)))
    }
}

#[cfg(feature = "htsjdk-jni")]
use crate::{
    gatk_variant_context_utils::isSpanningDeletionOnly,
    gatk_vcf_constants::SpanningDeletionAlleles, interval_utils::getSpanningIntervals,
    simple_interval::SimpleInterval,
};
#[cfg(feature = "htsjdk-jni")]
use jni::{objects::JObject, JNIEnv};

pub const PHASED_HOM_VAR_STRING: &str = "1|1";
pub const ONLY_OUTPUT_CALLS_STARTING_IN_INTERVALS_FULL_NAME: &str =
    "only-output-calls-starting-in-intervals";
pub const ALL_SITES_LONG_NAME: &str = "include-non-variant-sites";
pub const ALL_SITES_SHORT_NAME: &str = "all-sites";
pub const KEEP_COMBINED_LONG_NAME: &str = "keep-combined-raw-annotations";
pub const KEEP_COMBINED_SHORT_NAME: &str = "keep-combined";
pub const FORCE_OUTPUT_INTERVALS_NAME: &str = "force-output-intervals";
pub const SOMATIC_QUALITY_THRESHOLD_NAME: &str = "somatic-quality-threshold";

#[cfg(feature = "htsjdk-jni")]
pub fn transformTraversalIntervals(
    env: &mut JNIEnv,
    getIntervals: Vec<SimpleInterval>,
    sequenceDictionary: &JObject,
    mergeInputIntervals: bool,
) -> HtsResult<Vec<SimpleInterval>> {
    if mergeInputIntervals {
        getSpanningIntervals(env, &getIntervals, sequenceDictionary)
    } else {
        Ok(getIntervals)
    }
}

pub const fn requiresReference() -> bool {
    true
}
pub const fn useVariantAnnotations() -> bool {
    true
}

/// State retained between consecutive apply calls. None means the argument
/// list was empty, even if a supplied interval file could itself be empty.
#[cfg(feature = "htsjdk-jni")]
pub struct GenotypeGVCFs<'a, 'j, W = JObject<'j>> {
    pub includeNonVariants: bool,
    pub forceOutputIntervals: Option<&'a JObject<'j>>,
    pub vcfWriter: &'a W,
    pub deletions: &'a SpanningDeletionAlleles<'j>,
}

#[cfg(feature = "htsjdk-jni")]
impl<W: GenotypeWriter> GenotypeGVCFs<'_, '_, W> {
    /// The caller binds the locus, source variants, contexts and genotyping
    /// arguments to callRegion. Only the per-locus forceOutput flag is added here.
    pub fn apply<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        loc: &JObject,
        callRegion: impl FnOnce(&mut JNIEnv<'j>, bool) -> HtsResult<JObject<'j>>,
    ) -> HtsResult<()> {
        let inForceOutputIntervals = match self.forceOutputIntervals {
            Some(detector) => env
                .call_method(
                    detector,
                    "overlapsAny",
                    "(Lhtsjdk/samtools/util/Locatable;)Z",
                    &[loc.into()],
                )?
                .z()?,
            None => false,
        };
        let forceOutput = self.includeNonVariants || inForceOutputIntervals;
        let regenotypedVC = callRegion(env, forceOutput)?;
        if !regenotypedVC.is_null()
            && (forceOutput || !isSpanningDeletionOnly(env, &regenotypedVC, self.deletions)?)
        {
            self.vcfWriter.add(env, &regenotypedVC)?;
        }
        Ok(())
    }

    pub fn closeTool(&self, env: &mut JNIEnv) -> HtsResult<()> {
        self.vcfWriter.close(env)
    }
}

/// Support both a caller-owned HTSJDK writer and the GATKTool writer chain.
#[cfg(feature = "htsjdk-jni")]
pub trait GenotypeWriter {
    fn writeHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()>;
    fn add(&self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()>;
    /// By default applyFailure receives the original Java list. The CLI
    /// can also report a singleton failure directly from its driving VC.
    fn acceptsDirectVariant(&self) -> bool {
        false
    }
    fn applyFailure(&self, _: &mut JNIEnv, _: &JObject, error: Failure) -> Failure {
        error
    }
    fn close(&self, env: &mut JNIEnv) -> HtsResult<()>;
}

#[cfg(feature = "htsjdk-jni")]
impl GenotypeWriter for JObject<'_> {
    fn writeHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        env.call_method(self, "writeHeader", "(Lhtsjdk/variant/vcf/VCFHeader;)V", &[header.into()])?;
        Ok(())
    }

    fn add(&self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()> {
        env.call_method(self, "add", "(Lhtsjdk/variant/variantcontext/VariantContext;)V", &[variant.into()])?;
        Ok(())
    }

    fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        if !self.is_null() {
            env.call_method(self, "close", "()V", &[])?;
        }
        Ok(())
    }
}

#[cfg(feature = "htsjdk-jni")]
use crate::java_stack_trace::{self, Site};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::{GlobalRef, JThrowable};
#[cfg(feature = "htsjdk-jni")]
use std::cell::RefCell;

#[cfg(feature = "htsjdk-jni")]
const TOOL: &str = "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs";
#[cfg(feature = "htsjdk-jni")]
const WALKER: &str = "org.broadinstitute.hellbender.engine.VariantLocusWalker";

#[cfg(feature = "htsjdk-jni")]
struct ToolWriter {
    inner: RefCell<Box<dyn crate::sharding_vcf_writer::VariantContextWriter>>,
    byVariant: bool,
    // Retain the actual primary throwable only on a failed write, so that
    // the JVM can render any subsequent suppressed close and common frames.
    primary: RefCell<Option<GlobalRef>>,
}

#[cfg(feature = "htsjdk-jni")]
impl GenotypeWriter for ToolWriter {
    fn acceptsDirectVariant(&self) -> bool {
        self.byVariant
    }
    fn writeHeader(&self, env: &mut JNIEnv, header: &JObject) -> HtsResult<()> {
        self.inner.borrow_mut().writeHeader(env, header)
    }
    fn add(&self, env: &mut JNIEnv, variant: &JObject) -> HtsResult<()> {
        self.inner.borrow_mut().add(env, variant).map_err(|error| {
            Site::new(TOOL, "apply", "GenotypeGVCFs.java", 338).propagates(env,error)
        })
    }
    fn applyFailure(&self, env: &mut JNIEnv, variants: &JObject, error: Failure) -> Failure {
        let (failure, captured) = java_stack_trace::capture_diagnostic(|| {
            self.traversalFailure(env, variants, error)
        });
        *self.primary.borrow_mut() = captured.map(|(thrown, _)| thrown);
        failure
    }
    fn close(&self, env: &mut JNIEnv) -> HtsResult<()> {
        self.inner.borrow_mut().close(env)
    }
}

#[cfg(feature = "htsjdk-jni")]
impl ToolWriter {
    fn traversalFailure(&self, env: &mut JNIEnv, variants: &JObject, error: Failure) -> Failure {
        if !env.exception_check().unwrap_or(false) {
            return error;
        }
        let walker = |name, line| Site::new(WALKER, name, "VariantLocusWalker.java", line);
        let visit = if self.byVariant {
            walker("lambda$traverse$0", 137)
        } else {
            walker("lambda$traverse$1", 168)
        };
        let mut failure = visit.propagates(env, error);
        // VariantLocusWalker reports the first input, including a spanning
        // record whose start can differ from the current output position.
        let prepared = (|| -> HtsResult<_> {
            let thrown = env.exception_occurred()?;
            env.exception_clear()?;
            let first = if self.byVariant && env.is_instance_of(
                variants, "htsjdk/variant/variantcontext/VariantContext",
            )? {
                env.new_local_ref(variants)?
            } else {
                env.call_method(variants, "get", "(I)Ljava/lang/Object;", &[0.into()])?.l()?
            };
            let frames = crate::jexl_expression_read_tag_value_filter::ordered_apply_frames(
                env, &first, self.byVariant,
            ).unwrap_or_default();
            if env.exception_check()? {
                env.exception_clear()?;
            }
            let caught = if env.is_instance_of(&thrown,"java/lang/IllegalStateException")? {
                let contig=crate::reference_types::text(env,&first,"getContig")?;
                let start=env.call_method(&first,"getStart","()I",&[])?.i()?;
                let description=crate::reference_types::text(env,&first,"toString")?;
                let (prefix, site) = if self.byVariant {
                    ("Exception thrown at",walker("lambda$traverse$0",144))
                } else {
                    ("Exception thrown at first variant start",walker("lambda$traverse$1",175))
                };
                let message=env.new_string(format!("{prefix} {contig}:{start} {description}"))?;
                Some(java_stack_trace::wrap_native_cause(
                    env,&thrown,&message,java_stack_trace::GATK_EXCEPTION,site,
                )?)
            } else {
                env.throw(thrown)?;
                None
            };
            Ok((frames,caught))
        })();
        let (frames,caught)=match prepared {
            Ok(value)=>value,
            Err(e)=>return crate::reference_types::pending(env,e),
        };
        if let Some(wrapped)=caught {
            failure=wrapped;
        }
        for level in 0..if self.byVariant { 1 } else { 2 } {
            if level == 1 {
                failure = walker("lambda$traverse$2", 157).propagates(env, failure);
            }
            for frame in &frames {
                if java_stack_trace::append_external(env, frame.as_obj()).is_err() {
                    break;
                }
            }
        }
        let mut callers = crate::gatk_tool::variantWalkerCallers(false);
        callers[0].line = 1126;
        callers.insert(0, walker("traverse", if self.byVariant { 132 } else { 154 }));
        java_stack_trace::diagnostic(env, failure, &callers)
    }
}

/// Cache the export settings on first use, including the engine-specific
/// genotype limits. A failed initialization leaves the cache uninitialized.
pub fn getGenomicsDBOptions<'a, 'r>(
    genomicsDBOptions: &'a mut Option<crate::genomicsdb_options::GenomicsDBOptions<'r>>,
    reference: Option<&'r str>,
    genomicsdbArgs: &mut crate::genomicsdb_options::GenomicsDBArgumentCollection,
    maxAlternateAlleles: i32,
    maxGenotypeCount: i32,
) -> HtsResult<&'a crate::genomicsdb_options::GenomicsDBOptions<'r>> {
    match genomicsDBOptions {
        Some(options) => Ok(options),
        None => Ok(genomicsDBOptions.insert(
            crate::genomicsdb_options::GenomicsDBOptions::forGenotypeGVCFs(
                reference,
                genomicsdbArgs,
                maxAlternateAlleles,
                maxGenotypeCount,
            )?,
        )),
    }
}

pub fn getDefaultVariantAnnotationGroups() -> &'static [&'static str] {
    &["StandardAnnotation"]
}

/// Resolve requested names against the enabled annotations. Iterating the
/// command line in order preserves the first missing name in an error.
#[cfg(feature = "htsjdk-jni")]
pub fn getAnnotationsToKeep(
    pluginDescriptor: &crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    genotypeGVCFsAnnotationArgs: &crate::genotype_gvcfs_annotation_argument_collection::GenotypeGVCFsAnnotationArgumentCollection,
) -> HtsResult<std::collections::BTreeSet<&'static str>> {
    use crate::genotype_gvcfs_annotation_argument_collection::KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME;
    let resolvedInstancesMap = pluginDescriptor.getResolvedInstancesMap();
    genotypeGVCFsAnnotationArgs.getKeepSpecifiedCombinedAnnotationNames().iter().map(|name| {
        resolvedInstancesMap.get(name.as_str()).copied().ok_or_else(||crate::reference_types::Failure(2,
            format!("Requested --{KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME}: {name} was not found in annotation list. Was it excluded with --annotations-to-exclude or not provided with --annotation?")
        ))
    }).collect()
}

#[cfg(feature = "htsjdk-jni")]
pub(crate) struct PluginDescriptors {
    pub readFilterDescriptor: crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
    pub annotationDescriptor: crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
}

/// GenotypeGVCFs always enables variant annotations and inherits the
/// WellformedReadFilter default from GATKTool.
#[cfg(feature = "htsjdk-jni")]
pub(crate) fn getPluginDescriptors(
    config: &crate::gatk_config::GATKConfig,
) -> HtsResult<PluginDescriptors> {
    use crate::read_walker::filter_options::header::{checkPluginConstructors, GATKReadFilterPluginDescriptor};
    checkPluginConstructors(config.read_filter_packages())?;
    Ok(PluginDescriptors {
        readFilterDescriptor: GATKReadFilterPluginDescriptor {
            discovered: config.discoveredReadFilters(),
            tool_default: Some("WellformedReadFilter"),
            ..Default::default()
        },
        annotationDescriptor: crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor::withPackages(
            getDefaultVariantAnnotationGroups(), config.get("annotation_packages"),
        ),
    })
}

/// Annotation initialization in onTraversalStart. The walker registers
/// its side input with FeatureManager before constructing this engine.
#[cfg(feature = "htsjdk-jni")]
pub fn initializeAnnotationEngine(
    plugin: &crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    args: &crate::genotype_gvcfs_annotation_argument_collection::GenotypeGVCFsAnnotationArgumentCollection,
    dbSNP: Option<(&str, Option<&str>)>,
    keepCombined: bool,
) -> HtsResult<crate::variant_annotator_engine::VariantAnnotatorEngine> {
    let keep = getAnnotationsToKeep(plugin, args)?;
    let mut engine = crate::variant_annotator_engine::VariantAnnotatorEngine::new(
        plugin, false, false, keepCombined, &keep,
    )?;
    // Both branches of regenotypeVC pass null read likelihoods.
    engine.noReadLikelihoods = true;
    if let Some((path, tag)) = dbSNP {
        engine.initializeOverlapAnnotator(path, tag);
    }
    Ok(engine)
}

#[cfg(feature = "htsjdk-jni")]
use crate::{
    feature_manager::FeatureManager,
    genotype_calculation_argument_collection::GenotypeCalculationArgumentCollection,
    genotype_gvcfs_engine::{GenotypeGVCFsEngine, GermlineCalls},
    genomicsdb_options::{GenomicsDBArgumentCollection, GenomicsDBOptions},
    reference_context::ReferenceContext,
    reference_data_source::ReferenceDataSource,
    reference_types::{text, Failure},
    variant_locus_walker::VariantLocusWalker,
};

/// Bind the feature context for one apply call. The two genotyping engines
/// and their warning and spanning-deletion state live across these borrows.
#[cfg(feature = "htsjdk-jni")]
pub trait GermlineTraversal {
    type Calls<'a>: for<'j> GermlineCalls<'j>
    where
        Self: 'a;

    fn atLocus<'a>(
        &'a mut self,
        features: &'a mut FeatureManager,
        loc: &'a SimpleInterval,
    ) -> Self::Calls<'a>;
}

#[cfg(feature = "htsjdk-jni")]
pub fn initializeDrivingVariants<'a, 'r>(
    env: &mut JNIEnv,
    features: &mut FeatureManager,
    drivingVariantFile: &'a str,
    genomicsDBOptions: &mut Option<GenomicsDBOptions<'r>>,
    reference: Option<&'r str>,
    genomicsdbArgs: &mut GenomicsDBArgumentCollection,
    genotypeArgs: &GenotypeCalculationArgumentCollection,
) -> HtsResult<VariantLocusWalker<'a>> {
    let options = getGenomicsDBOptions(
        genomicsDBOptions,
        reference,
        genomicsdbArgs,
        genotypeArgs.maxAlternateAlleles,
        genotypeArgs.maxGenotypeCount,
    )?;
    VariantLocusWalker::initializeDrivingVariants(env, features, drivingVariantFile, *options)
}

#[cfg(feature = "htsjdk-jni")]
fn sequenceName(env: &mut JNIEnv, dictionary: &JObject, index: i32) -> HtsResult<String> {
    let sequence = env.call_method(
        dictionary, "getSequence", "(I)Lhtsjdk/samtools/SAMSequenceRecord;", &[index.into()],
    )?.l()?;
    text(env, &sequence, "getSequenceName")
}

/// Retain the distinction between no --force-output-intervals argument
/// and an argument whose resolved interval list happens to be empty.
#[cfg(feature = "htsjdk-jni")]
pub fn initializeForceOutputIntervals<'j>(
    env: &mut JNIEnv<'j>,
    walker: &VariantLocusWalker,
    forceOutputIntervalStrings: &[String],
    includeNonVariants: bool,
) -> HtsResult<Option<JObject<'j>>> {
    use crate::java_stack_trace::Site;
    let traversal = |line| Site::new(
        "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs",
        "onTraversalStart", "GenotypeGVCFs.java", line,
    );
    let present = !forceOutputIntervalStrings.is_empty();
    if includeNonVariants && present {
        let mut frames = vec![traversal(284)];
        frames.extend(crate::gatk_tool::variantWalkerCallers(false));
        return Err(Failure(1, format!(
            "Illegal argument value: Force output (--{FORCE_OUTPUT_INTERVALS_NAME}) is incompatible with including non-variants (--{ALL_SITES_LONG_NAME} and --{ALL_SITES_SHORT_NAME}).  Use the latter to force genotyping at all sites and the former to force genotyping only at given sites.In both cases, variant sites are genotyped as usual."
        )).with_java_trace(
            "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue", &frames,
        ));
    }
    let dict = walker.getSequenceDictionaryForDrivingVariants().ok_or_else(|| {
        let parser = |line| Site::new(
            "org.broadinstitute.hellbender.utils.GenomeLocParser",
            "<init>", "GenomeLocParser.java", line,
        );
        let mut frames = vec![parser(74), parser(62), traversal(290)];
        frames.extend(crate::gatk_tool::variantWalkerCallers(false));
        Failure(1, "Failed to load reference dictionary".into()).with_java_trace(
            "org.broadinstitute.barclay.argparser.CommandLineException", &frames,
        )
    })?;
    let regions = crate::interval_utils::loadIntervals(env, forceOutputIntervalStrings, dict, false, true, 0)?;
    let list = env.new_object("java/util/ArrayList", "()V", &[])?;
    for region in regions {
        env.with_local_frame(10, |env| -> HtsResult<()> {
            let name = sequenceName(env, dict, region.index)?;
            let contig = env.new_string(name)?;
            let interval = env.new_object(
                "htsjdk/samtools/util/Interval", "(Ljava/lang/String;II)V",
                &[(&contig).into(), region.start.into(), region.stop.into()],
            )?;
            env.call_method(&list, "add", "(Ljava/lang/Object;)Z", &[(&interval).into()])?;
            Ok(())
        })?;
    }
    let detector = env.call_static_method(
        "htsjdk/samtools/util/OverlapDetector", "create",
        "(Ljava/util/List;)Lhtsjdk/samtools/util/OverlapDetector;", &[(&list).into()],
    )?.l()?;
    Ok(present.then_some(detector))
}

#[cfg(feature = "htsjdk-jni")]
fn referenceIntervals(env: &mut JNIEnv, reference: &dyn ReferenceDataSource) -> HtsResult<Vec<SimpleInterval>> {
    let dictionary = reference.getSequenceDictionary(env)?;
    crate::genome_loc_sorted_set::createSetFromSequenceDictionary(env, &dictionary)?
        .into_iter()
        .map(|loc| env.with_local_frame(8, |env| {
            let name = sequenceName(env, &dictionary, loc.index)?;
            SimpleInterval::new(Some(&name), loc.start, loc.stop).map_err(|err| Failure(3, err.to_string()))
        }))
        .collect()
}

#[cfg(feature = "htsjdk-jni")]
impl<W: GenotypeWriter> GenotypeGVCFs<'_, '_, W> {
    /// The caller owns the reference, manager and writer. User intervals have
    /// already passed through transformTraversalIntervals. None selects the
    /// entire input in variant mode and reference territory in locus mode.
    #[allow(clippy::too_many_arguments)]
    pub fn traverseGermline(
        &self,
        env: &mut JNIEnv,
        walker: &mut VariantLocusWalker,
        userIntervals: Option<&[SimpleInterval]>,
        reference: &mut dyn ReferenceDataSource,
        features: &mut FeatureManager,
        engine: &GenotypeGVCFsEngine,
        calls: &mut impl GermlineTraversal,
    ) -> HtsResult<()> {
        self.traverse(env, walker, userIntervals, reference, features, engine, calls, None)
    }

    #[allow(clippy::too_many_arguments)]
    fn traverse(
        &self,
        env: &mut JNIEnv,
        walker: &mut VariantLocusWalker,
        userIntervals: Option<&[SimpleInterval]>,
        reference: &mut dyn ReferenceDataSource,
        features: &mut FeatureManager,
        engine: &GenotypeGVCFsEngine,
        calls: &mut impl GermlineTraversal,
        mut meter: Option<&mut crate::progress_meter::ProgressMeter>,
    ) -> HtsResult<()> {
        let byVariant = !self.includeNonVariants && self.forceOutputIntervals.is_none();
        let referenceSpans;
        let intervals = match userIntervals {
            Some(intervals) => intervals,
            None if byVariant => &[],
            None => {
                referenceSpans = referenceIntervals(env, reference)?;
                &referenceSpans
            }
        };
        // The reader opens a fresh JNI local frame for each record. Pin
        // traversal-owned handles once, so no per-site local can escape.
        let input = env.new_global_ref(engine.inputVCFHeader)?;
        let output = env.new_global_ref(engine.outputHeader)?;
        let keys = env.new_global_ref(engine.requestedReducibleKeys)?;
        let bound = GenotypeGVCFsEngine {
            inputVCFHeader: input.as_obj(),
            outputHeader: output.as_obj(),
            requestedReducibleKeys: keys.as_obj(),
            ..*engine
        };
        // Forced intervals change output at individual loci, not ownership
        // of the driving DB records. callRegion chooses the mode per locus.
        let privateDB =
            crate::io_utils::getGenomicsDBPath(walker.getDrivingVariantsFeatureInput().0).is_some();
        let direct = byVariant && privateDB && !engine.includeNonVariants
            && engine.merger.somaticInput.is_none() && self.vcfWriter.acceptsDirectVariant();
        let lastContigLength = RefCell::new(None);
        let apply = |env: &mut JNIEnv, interval: &SimpleInterval, loc: &JObject, variants: &JObject| {
            let mut context = ReferenceContext::new(Some(&mut *reference), Some(interval.clone()));
            if direct {
                context.useTraversalLength(&lastContigLength);
            }
            let mut current = calls.atLocus(features, interval);
            self.apply(env, loc, |env, force| {
                use crate::reference_confidence_variant_context_merger::MergeInput;
                let input = if direct {
                    MergeInput::DatabaseRecord
                } else if !privateDB {
                    MergeInput::External
                } else if force || engine.includeNonVariants {
                    MergeInput::DatabaseAllSites
                } else {
                    MergeInput::DatabaseVariants
                };
                bound.callRegionForTraversal(
                    env, interval, variants, &mut context, &mut current, force, input,
                ).map_err(|e| {
                    if env.exception_check().unwrap_or(false) {
                        Site::new(TOOL, "apply", "GenotypeGVCFs.java", 334).propagates(env,e)
                    } else { e }
                })
            }).map_err(|error| self.vcfWriter.applyFailure(env, variants, error))?;
            if let Some(progress) = meter.as_deref_mut() {
                if loc.is_null() {
                    // Only format the one-base interval on a polling boundary.
                    progress.update(env, |_| {
                        Ok(Some((interval.getContig().to_owned(), interval.getStart())))
                    })?;
                } else {
                    progress.update_locatable(env, loc)?;
                }
            }
            Ok(())
        };
        if byVariant {
            walker.traverseRecords(env, intervals, direct, apply)
        } else {
            walker.traverseLoci(env, intervals, self.forceOutputIntervals.is_some(), apply)
        }
    }
}

#[cfg(feature = "htsjdk-jni")]
pub struct GermlineArguments<'a> {
    pub genotypeArgs: &'a GenotypeCalculationArgumentCollection<'a>,
    pub plugin: &'a crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
    pub annotationArgs: &'a crate::genotype_gvcfs_annotation_argument_collection::GenotypeGVCFsAnnotationArgumentCollection,
    /// Register this input in the feature manager before traversal.
    pub dbSNP: Option<(&'a str, Option<&'a str>)>,
    pub keepCombined: bool,
    pub forceOutputIntervalStrings: &'a [String],
    pub includeNonVariants: bool,
}

#[cfg(feature = "htsjdk-jni")]
pub struct GermlineOutput<'a, 'j> {
    pub path: &'a JObject<'j>,
    pub dictionary: &'a JObject<'j>,
    pub commandLine: &'a str,
    pub(crate) settings: &'a crate::gatk_tool::WriterArguments,
    pub(crate) intervals: &'a crate::optional_interval_argument_collection::OptionalIntervalArgumentCollection,
    pub(crate) mode: crate::interval_filtering_vcf_writer::Mode,
}

/// Unfiltered single-file output for library callers. The CLI supplies
/// its parsed writer arguments and filtering mode to onTraversalStart.
#[allow(clippy::too_many_arguments)]
#[cfg(feature = "htsjdk-jni")]
pub fn openGermlineOutput<'j>(
    env: &mut JNIEnv<'j>,
    walker: &VariantLocusWalker,
    args: &GermlineArguments,
    path: &JObject,
    dictionary: &JObject,
    commandLine: &str,
    createOutputVariantIndex: bool,
    addOutputVCFCommandLine: bool,
) -> HtsResult<GermlineRun<'j>> {
    let settings = crate::gatk_tool::WriterArguments {
        createOutputVariantIndex, addOutputVCFCommandLine, ..Default::default()
    };
    onTraversalStart(env, walker, args, &GermlineOutput {
        path, dictionary, commandLine,
        settings: &settings,
        intervals: &Default::default(),
        mode: Default::default(),
    })
}

#[must_use = "call finish with the traversal result, including on errors"]
#[cfg(feature = "htsjdk-jni")]
pub struct GermlineRun<'j> {
    includeNonVariants: bool,
    forceOutputIntervals: Option<JObject<'j>>,
    inputVCFHeader: JObject<'j>,
    annotationEngine: crate::variant_annotator_engine::VariantAnnotatorEngine,
    merger: crate::reference_confidence_variant_context_merger::ReferenceConfidenceVariantContextMerger,
    engine: Option<crate::genotype_gvcfs_engine::InitializedEngine<'j>>,
    deletions: SpanningDeletionAlleles<'j>,
    writer: ToolWriter,
}

/// GATKTool checks the original output mode before onTraversalStart
/// applies the deprecated only-output-calls-starting-in-intervals alias.
#[cfg(feature = "htsjdk-jni")]
pub fn missingOutputFilteringIntervals() -> Failure {
    crate::gatk_tool::missingOutputFilteringIntervalsFor(crate::java_stack_trace::Site::new(
        "org.broadinstitute.hellbender.engine.VariantLocusWalker",
        "onStartup", "VariantLocusWalker.java", 63,
    ))
}

#[cfg(feature = "htsjdk-jni")]
pub fn onTraversalStart<'j>(
    env: &mut JNIEnv<'j>,
    walker: &VariantLocusWalker,
    args: &GermlineArguments,
    output: &GermlineOutput,
) -> HtsResult<GermlineRun<'j>> {
    let forceOutputIntervals = initializeForceOutputIntervals(
        env, walker, args.forceOutputIntervalStrings, args.includeNonVariants,
    )?;
    let inputVCFHeader = walker.getHeaderForVariants(env)?;
    let mut annotationEngine = initializeAnnotationEngine(
        args.plugin, args.annotationArgs, args.dbSNP, args.keepCombined,
    )?;
    let merger = crate::reference_confidence_variant_context_merger::ReferenceConfidenceVariantContextMerger::new(true);
    let lines = crate::gatk_tool::getDefaultToolVCFHeaderLines(
        env, output.settings.addOutputVCFCommandLine, "GenotypeGVCFs", output.commandLine,
    )?;
    let inner = crate::gatk_tool::createVCFWriter(
        env, "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs",
        output.path, output.dictionary, output.settings, output.intervals, output.mode,
    ).map_err(|error| {
        if error.0 != 3 {
            return error;
        }
        let mut sites = vec![crate::java_stack_trace::Site::new(
            "org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs",
            "onTraversalStart", "GenotypeGVCFs.java", 308,
        )];
        sites.extend(crate::gatk_tool::variantWalkerCallers(false));
        crate::java_stack_trace::diagnostic(env, error, &sites)
    })?;
    let writer = ToolWriter {
        inner: RefCell::new(inner),
        byVariant: !args.includeNonVariants && forceOutputIntervals.is_none(),
        primary: RefCell::new(None),
    };
    let setup = (|| -> HtsResult<_> {
        let engine = crate::genotype_gvcfs_engine::initialize(
            env, args, &mut annotationEngine, &inputVCFHeader, &lines, &writer,
        )?;
        let allele = env.find_class("htsjdk/variant/variantcontext/Allele")?;
        Ok((engine, SpanningDeletionAlleles::new(env, &allele)?))
    })();
    let (engine, deletions) = setup.map_err(|error| {
        let error = crate::reference_types::pending(env, error);
        let _ = writer.close(env).map_err(|e| crate::reference_types::pending(env, e));
        error
    })?;
    Ok(GermlineRun {
        includeNonVariants: args.includeNonVariants,
        forceOutputIntervals, inputVCFHeader, annotationEngine, merger,
        engine: Some(engine), deletions, writer,
    })
}

#[cfg(feature = "htsjdk-jni")]
impl GermlineRun<'_> {
    pub(crate) fn setSomaticInput(
        &mut self,
        thresholds: crate::genotype_gvcfs_engine::SomaticThresholds,
        maxAlternateAlleles: i32,
    ) {
        self.merger.somaticInput = Some((thresholds, maxAlternateAlleles));
    }

    pub fn traverse(
        &mut self,
        env: &mut JNIEnv,
        walker: &mut VariantLocusWalker,
        intervals: Option<&[SimpleInterval]>,
        reference: &mut dyn ReferenceDataSource,
        features: &mut FeatureManager,
        meter: Option<&mut crate::progress_meter::ProgressMeter>,
    ) -> HtsResult<()> {
        let state = self.engine.take().ok_or("GenotypeGVCFs traversal already started")?;
        let engine = GenotypeGVCFsEngine {
            includeNonVariants: self.includeNonVariants,
            dragStrMaximumLength: None,
            dontUseDragstrPriors: state.dontUseDragstrPriors,
            inputVCFHeader: &self.inputVCFHeader,
            outputHeader: &state.outputHeader,
            keepSB: state.keepSB,
            requestedReducibleKeys: &state.requestedReducibleKeys,
            merger: &self.merger,
        };
        let mut calls = crate::genotype_gvcfs_engine::GermlineGenotyping {
            genotyping: state.genotyping,
            annotations: &self.annotationEngine,
            spanning: &self.deletions,
        };
        let tool = GenotypeGVCFs {
            includeNonVariants: self.includeNonVariants,
            forceOutputIntervals: self.forceOutputIntervals.as_ref(),
            vcfWriter: &self.writer,
            deletions: &self.deletions,
        };
        tool.traverse(env, walker, intervals, reference, features, &engine, &mut calls, meter)
            .map_err(|error| crate::reference_types::pending(env, error))
    }

    /// GATKTool.doWork closes the writer via try-with-resources. A
    /// traversal failure stays primary even when closing a shard also fails.
    pub fn finish(self, env: &mut JNIEnv, result: HtsResult<()>) -> HtsResult<()> {
        let closed = self.writer.close(env);
        let Err(error) = closed else { return result };
        let mut callers = crate::gatk_tool::variantWalkerCallers(false);
        callers[0].line = if result.is_err() { 1123 } else { 1131 };
        callers.insert(0, Site::new(TOOL, "closeTool", "GenotypeGVCFs.java", 346));
        let (closed, secondary) = java_stack_trace::capture_diagnostic(|| {
            java_stack_trace::diagnostic(env, error, &callers)
        });
        let Err(original) = result else { return Err(closed) };
        let (Some(primary), Some((other, _))) = (self.writer.primary.into_inner(), secondary) else {
            return Err(original);
        };
        let attach = (|| -> HtsResult<()> {
            env.call_method(&primary, "addSuppressed", "(Ljava/lang/Throwable;)V", &[other.as_obj().into()])?;
            let thrown = env.new_local_ref(&primary)?;
            env.throw(JThrowable::from(thrown))?;
            Ok(())
        })();
        if attach.is_err() {
            let _ = env.exception_clear();
            return Err(original);
        }
        Err(java_stack_trace::diagnostic(env, original, &[]))
    }

    pub fn closeTool(self, env: &mut JNIEnv) -> HtsResult<()> {
        self.finish(env, Ok(()))
    }
}
