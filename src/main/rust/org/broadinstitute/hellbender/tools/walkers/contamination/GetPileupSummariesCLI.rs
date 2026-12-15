//! Command-line bindings for the feature input, read filters and AF limits.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{Argument, Cardinality},
    feature_data_source::IndexedFeatureSource,
    gatk_annotation_plugin_descriptor::doubleValue,
    get_pileup_summaries::{self as tool, traversal},
    locus_walker::LocusWalker,
    locus_walker_cli::{self as cli, LocusProgram},
    reference_types::HtsResult,
    variant_walker::arguments::arg,
};
use jni::JNIEnv;
use std::{ffi::OsString, process::ExitCode};

const MIN_SITE_AF_LONG_NAME: &str = "minimum-population-allele-frequency";
const MAX_SITE_AF_LONG_NAME: &str = "maximum-population-allele-frequency";
const MIN_SITE_AF_SHORT_NAME: &str = "min-af";
const MAX_SITE_AF_SHORT_NAME: &str = "max-af";

struct Parameters {
    variants: Option<String>,
    minPopulationAlleleFrequency: f64,
    maxPopulationAlleleFrequency: f64,
}
impl Default for Parameters {
    fn default() -> Self {
        Self {
            variants: None,
            minPopulationAlleleFrequency: traversal::DEFAULT_MIN_POPULATION_AF,
            maxPopulationAlleleFrequency: traversal::DEFAULT_MAX_POPULATION_AF,
        }
    }
}
impl LocusProgram for Parameters {
    const OWNER: &'static str = traversal::OWNER;
    const TOOL: &'static str = "GetPileupSummaries";
    const NEEDS_REFERENCE: bool = tool::requiresReference();
    const NEEDS_INTERVALS: bool = tool::requiresIntervals();
    const NEEDS_FEATURES: bool = tool::requiresFeatures();
    const MINIMUM_MAPPING_QUALITY: i32 = traversal::DEFAULT_MINIMUM_MAPPING_QUALITY;
    const ARGUMENTS: &'static [Argument] = &[
        arg("output", "O", "File", Cardinality::Optional),
        arg("variant", "V", "FeatureInput", Cardinality::Optional),
        arg(
            MIN_SITE_AF_LONG_NAME,
            MIN_SITE_AF_SHORT_NAME,
            "Double",
            Cardinality::Optional,
        ),
        arg(
            MAX_SITE_AF_LONG_NAME,
            MAX_SITE_AF_SHORT_NAME,
            "Double",
            Cardinality::Optional,
        ),
    ];
    fn getDefaultReadFilters() -> &'static [&'static str] {
        traversal::getDefaultReadFilters()
    }
    fn variants(&self) -> Option<&str> {
        self.variants.as_deref()
    }
    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, values: &[String]) -> HtsResult<()> {
        match field.name {
            "variant" => self.variants = values.first().cloned(),
            MIN_SITE_AF_LONG_NAME => {
                self.minPopulationAlleleFrequency = doubleValue(env, field.name, &values[0])?
            }
            MAX_SITE_AF_LONG_NAME => {
                self.maxPopulationAlleleFrequency = doubleValue(env, field.name, &values[0])?
            }
            _ => unreachable!("registered pileup argument"),
        }
        Ok(())
    }
    fn doWork<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        walker: &mut LocusWalker<'_, 'j>,
        variants: Option<&mut IndexedFeatureSource>,
    ) -> HtsResult<()> {
        let source = variants.expect("required feature source checked during startup");
        let mut tool = traversal::GetPileupSummaries::new(
            walker.options.output.as_deref(),
            self.minPopulationAlleleFrequency,
            self.maxPopulationAlleleFrequency,
        );
        tool.doWork(env, walker, source)
    }
}
pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    cli::run_worker_os::<Parameters>(env, args)
}
pub fn run_os(args: &[OsString]) -> ExitCode {
    cli::run_os::<Parameters>(args)
}
