//! LearnReadOrientationModel command-line arguments and File bindings.
#![allow(non_snake_case)]

use crate::{
    command_line_program::{
        self as program,
        file_collection::{file, AdditionalOptions, FileCollectionProgram, Options},
        Argument, Cardinality,
    },
    f1r2_filter_constants::DEFAULT_MAX_DEPTH,
    gatk_annotation_plugin_descriptor::doubleValue,
    java_stack_trace::Site,
    learn_read_orientation_model as model,
    reference_types::{Failure, HtsResult},
    variant_walker::arguments::{arg, integer},
};
use jni::JNIEnv;
use std::{ffi::OsString, process::ExitCode};

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.readorientation.LearnReadOrientationModel";
const EM_CONVERGENCE_THRESHOLD_LONG_NAME: &str = "convergence-threshold";
const MAX_EM_ITERATIONS_LONG_NAME: &str = "num-em-iterations";
const MAX_DEPTH_LONG_NAME: &str = "max-depth";
const PROGRAM: FileCollectionProgram<Parameters> = FileCollectionProgram {
    tool: "LearnReadOrientationModel",
    owner: OWNER,
    fields: &[
        arg("input", "I", "File", Cardinality::ManyRequired),
        arg("output", "O", "File", Cardinality::Required),
        arg(
            EM_CONVERGENCE_THRESHOLD_LONG_NAME,
            "",
            "Double",
            Cardinality::Optional,
        ),
        arg(
            MAX_EM_ITERATIONS_LONG_NAME,
            "",
            "Integer",
            Cardinality::Optional,
        ),
        arg(MAX_DEPTH_LONG_NAME, "", "Integer", Cardinality::Optional),
        program::GATK_CONFIG_FILE,
        program::VERBOSITY,
        program::NIO_PROJECT_FOR_REQUESTER_PAYS,
        program::NIO_MAX_REOPENS,
        program::QUIET,
        program::tmpDir,
        program::useJdkDeflater,
        program::useJdkInflater,
    ],
    doWork,
};

struct Parameters {
    convergenceThreshold: f64,
    maxEMIterations: i32,
    maxDepth: i32,
}

impl Default for Parameters {
    fn default() -> Self {
        Self {
            convergenceThreshold: model::DEFAULT_CONVERGENCE_THRESHOLD,
            maxEMIterations: model::DEFAULT_MAX_ITERATIONS,
            maxDepth: DEFAULT_MAX_DEPTH,
        }
    }
}

impl AdditionalOptions for Parameters {
    const USE_CALLER_SCOPE: bool = true;

    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, value: Option<&str>) -> HtsResult<()> {
        let Some(value) = value else { return Ok(()) };
        match field.name {
            EM_CONVERGENCE_THRESHOLD_LONG_NAME => {
                self.convergenceThreshold = doubleValue(env, field.name, value)?
            }
            MAX_EM_ITERATIONS_LONG_NAME => self.maxEMIterations = integer(env, field.name, value)?,
            MAX_DEPTH_LONG_NAME => self.maxDepth = integer(env, field.name, value)?,
            _ => {}
        }
        Ok(())
    }
}

fn doWork(env: &mut JNIEnv, options: &Options<Parameters>) -> HtsResult<&'static str> {
    let inputs = options
        .input
        .iter()
        .map(|path| env.with_local_frame_returning_local(4, |env| file(env, path)))
        .collect::<HtsResult<Vec<_>>>()?;
    let Some(path) = options.output.as_deref() else {
        return Err(Site::new(OWNER, "doWork", "LearnReadOrientationModel.java", 78).native(Failure(
            3,
            r#"java.lang.NullPointerException: Cannot invoke "java.io.File.getAbsolutePath()" because "this.outputTarGz" is null"#.into(),
        )));
    };
    let output = file(env, path)?;
    let settings = &options.additional;
    model::doWork(
        env,
        &inputs,
        &output,
        settings.convergenceThreshold,
        settings.maxEMIterations,
        settings.maxDepth,
        program::toolInfo,
    )?;
    Ok("SUCCESS")
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    PROGRAM.run_os(args)
}
pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    PROGRAM.run_worker_os(env, args)
}
