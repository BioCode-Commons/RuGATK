//! GetNormalArtifactData command-line arguments and traversal.
#![allow(non_snake_case)]
use crate::{
    command_line_program::{file_collection::file, Argument, Cardinality},
    gatk_annotation_plugin_descriptor::doubleValue,
    get_normal_artifact_data::GetNormalArtifactData,
    java_stack_trace::CallerScope,
    locus_walker::LocusWalker,
    locus_walker_cli::{self as cli, work, LocusProgram},
    reference_types::HtsResult,
    variant_walker::arguments::arg,
};
use jni::{objects::JObject, JNIEnv};
use std::{ffi::OsString, process::ExitCode};

const NORMAL_SAMPLE_LONG_NAME: &str = "normal-sample";
const NORMAL_SAMPLE_SHORT_NAME: &str = "normal";
const ERROR_PROB_NAME: &str = "error-prob";
const DEFAULT_ERROR_PROB: f64 = 0.001;

struct Parameters {
    normalSamples: Vec<String>,
    errorProb: f64,
}
impl Default for Parameters {
    fn default() -> Self {
        Self {
            normalSamples: Vec::new(),
            errorProb: DEFAULT_ERROR_PROB,
        }
    }
}
impl LocusProgram for Parameters {
    const OWNER: &'static str =
        "org.broadinstitute.hellbender.tools.walkers.mutect.GetNormalArtifactData";
    const TOOL: &'static str = "GetNormalArtifactData";
    const ARGUMENTS: &'static [Argument] = &[
        arg("output", "O", "File", Cardinality::Optional),
        arg(
            NORMAL_SAMPLE_LONG_NAME,
            NORMAL_SAMPLE_SHORT_NAME,
            "String",
            Cardinality::ManyRequired,
        ),
        arg(ERROR_PROB_NAME, "", "Double", Cardinality::Optional),
    ];

    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, values: &[String]) -> HtsResult<()> {
        match field.name {
            NORMAL_SAMPLE_LONG_NAME => self.normalSamples = values.to_vec(),
            // BinomialDistribution checks the range on the first eligible observation.
            ERROR_PROB_NAME => self.errorProb = doubleValue(env, field.name, &values[0])?,
            _ => unreachable!("registered normal artifact argument"),
        }
        Ok(())
    }

    fn doWork<'j>(
        &self,
        env: &mut JNIEnv<'j>,
        walker: &mut LocusWalker<'_, 'j>,
        _variants: Option<&mut crate::feature_data_source::IndexedFeatureSource>,
    ) -> HtsResult<()> {
        let mut tool = GetNormalArtifactData::new(env, &self.normalSamples, self.errorProb)?;
        let output = match walker.options.output.as_deref() {
            Some(path) => file(env, path)?,
            None => JObject::null(),
        };
        let header = walker.engine.getHeaderForReads(env)?;
        walker.meter.start(env)?;
        {
            let _traverse = CallerScope::enter(&[work(1126)]);
            walker.traverse::<false>(env, &header, |env, pileup, reference| {
                tool.apply(env, pileup, reference)
            })?;
        }
        if !walker.meter.stopped() {
            walker.meter.stop(env)?;
        }
        let _success = CallerScope::enter(&[work(1130)]);
        tool.onTraversalSuccess(env, &output)
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    cli::run_worker_os::<Parameters>(env, args)
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    cli::run_os::<Parameters>(args)
}
