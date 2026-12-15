//! CalculateContamination command arguments for the native launcher.
#![allow(non_snake_case)]

use crate::{
    command_line_program::{
        self as program,
        file_collection::{file, AdditionalOptions, FileCollectionProgram, Options},
        Argument, Cardinality,
    },
    gatk_annotation_plugin_descriptor::doubleValue,
    java_stack_trace::Site,
    reference_types::HtsResult,
    variant_walker::arguments::arg,
};
use jni::{objects::JObject, JNIEnv};
use std::{ffi::OsString, process::ExitCode};

const OWNER: &str =
    "org.broadinstitute.hellbender.tools.walkers.contamination.CalculateContamination";
const MATCHED_NORMAL_LONG_NAME: &str = "matched-normal";
const TUMOR_SEGMENTATION_LONG_NAME: &str = "tumor-segmentation";
const LOW_COVERAGE_RATIO_THRESHOLD_NAME: &str = "low-coverage-ratio-threshold";
const HIGH_COVERAGE_RATIO_THRESHOLD_NAME: &str = "high-coverage-ratio-threshold";

const PROGRAM: FileCollectionProgram<Parameters> = FileCollectionProgram {
    tool: "CalculateContamination",
    owner: OWNER,
    fields: &[
        arg("input", "I", "File", Cardinality::Required),
        arg(
            MATCHED_NORMAL_LONG_NAME,
            "matched",
            "File",
            Cardinality::Optional,
        ),
        arg("output", "O", "File", Cardinality::Required),
        arg(
            TUMOR_SEGMENTATION_LONG_NAME,
            "segments",
            "File",
            Cardinality::Optional,
        ),
        arg(
            LOW_COVERAGE_RATIO_THRESHOLD_NAME,
            "",
            "Double",
            Cardinality::Optional,
        ),
        arg(
            HIGH_COVERAGE_RATIO_THRESHOLD_NAME,
            "",
            "Double",
            Cardinality::Optional,
        ),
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

#[derive(Default)]
struct Parameters {
    matchedPileupSummariesTable: Option<String>,
    outputTumorSegmentation: Option<String>,
}

impl AdditionalOptions for Parameters {
    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, value: Option<&str>) -> HtsResult<()> {
        match field.name {
            MATCHED_NORMAL_LONG_NAME => self.matchedPileupSummariesTable = value.map(str::to_owned),
            TUMOR_SEGMENTATION_LONG_NAME => self.outputTumorSegmentation = value.map(str::to_owned),
            LOW_COVERAGE_RATIO_THRESHOLD_NAME | HIGH_COVERAGE_RATIO_THRESHOLD_NAME => {
                // Barclay validates these values even though javac inlined the
                // original final primitive fields in filterSitesByCoverage.
                if let Some(raw) = value {
                    doubleValue(env, field.name, raw)?;
                }
            }
            _ => {}
        }
        Ok(())
    }
}

fn doWork(env: &mut JNIEnv, options: &Options<Parameters>) -> HtsResult<&'static str> {
    let mut line = 116;
    crate::calculate_contamination::calculate(
        env,
        |env, field| {
            let path = match field {
                "inputPileupSummariesTable" => options.input.first(),
                "matchedPileupSummariesTable" => {
                    options.additional.matchedPileupSummariesTable.as_ref()
                }
                "outputTumorSegmentation" => options.additional.outputTumorSegmentation.as_ref(),
                "outputTable" => options.output.as_ref(),
                _ => return Err("Unknown CalculateContamination file field".into()),
            };
            match path {
                Some(path) => file(env, path),
                None => Ok(JObject::null()),
            }
        },
        &mut line,
    )
    .map_err(|e| {
        crate::record_table::at(
            e,
            &[Site::new(
                OWNER,
                "doWork",
                "CalculateContamination.java",
                line,
            )],
        )
    })?;
    Ok("SUCCESS")
}

pub fn run_os(args: &[OsString]) -> ExitCode {
    PROGRAM.run_os(args)
}
pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    PROGRAM.run_worker_os(env, args)
}
