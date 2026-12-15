//! Traversal intervals and per-locus output of GenotypeGVCFs.
#![allow(non_snake_case)]

use crate::{
    gatk_variant_context_utils::isSpanningDeletionOnly,
    gatk_vcf_constants::SpanningDeletionAlleles, interval_utils::getSpanningIntervals,
    reference_types::HtsResult, simple_interval::SimpleInterval,
};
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
pub struct GenotypeGVCFs<'a, 'j> {
    pub includeNonVariants: bool,
    pub forceOutputIntervals: Option<&'a JObject<'j>>,
    pub vcfWriter: &'a JObject<'j>,
    pub deletions: &'a SpanningDeletionAlleles<'j>,
}

impl GenotypeGVCFs<'_, '_> {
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
            env.call_method(
                self.vcfWriter,
                "add",
                "(Lhtsjdk/variant/variantcontext/VariantContext;)V",
                &[(&regenotypedVC).into()],
            )?;
        }
        Ok(())
    }

    pub fn closeTool(&self, env: &mut JNIEnv) -> HtsResult<()> {
        if !self.vcfWriter.is_null() {
            env.call_method(self.vcfWriter, "close", "()V", &[])?;
        }
        Ok(())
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

pub(crate) struct PluginDescriptors {
    pub readFilterDescriptor: crate::read_walker::filter_options::header::GATKReadFilterPluginDescriptor,
    pub annotationDescriptor: crate::gatk_annotation_plugin_descriptor::GATKAnnotationPluginDescriptor,
}

/// GenotypeGVCFs always enables variant annotations and inherits the
/// WellformedReadFilter default from GATKTool.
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
