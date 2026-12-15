//! Gather normal-artifact tables in input order, preserving duplicate input files.
#![allow(non_snake_case)]
use crate::normal_artifact_record::{NormalArtifactRecord, NormalArtifactWriter};
use crate::record_table::{at, file_to_path, finish, translate_io};
use crate::{
    command_line_program::{
        self as program,
        file_collection::{file, FileCollectionProgram, Options},
        Argument, Cardinality,
    },
    java_stack_trace::Site,
    reference_types::HtsResult,
};
use jni::JNIEnv;
use std::process::ExitCode;
const TOOL: &str = "GatherNormalArtifactData";
const OWNER: &str = "org.broadinstitute.hellbender.tools.walkers.mutect.GatherNormalArtifactData";
const FIELDS: &[Argument] = &[
    Argument {
        name: "input",
        short: "I",
        kind: "File",
        cardinality: Cardinality::ReadFilter(program::ReadFilterField {
            owner: None,
            member: "input",
            default_value: "[]",
            collection: true,
            primitive: false,
            optional: false,
            expand: true,
            advanced: false,
            mutex: &[],
            allowed: &[],
        }),
        doc: "an output of GetNormalArtifactData",
    },
    Argument {
        name: "output",
        short: "O",
        kind: "File",
        cardinality: Cardinality::Required,
        doc: "output",
    },
    program::GATK_CONFIG_FILE,
    program::VERBOSITY,
    program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    program::NIO_MAX_REOPENS,
    program::QUIET,
    program::tmpDir,
    program::useJdkDeflater,
    program::useJdkInflater,
];
const PROGRAM: FileCollectionProgram = FileCollectionProgram {
    tool: TOOL,
    owner: OWNER,
    fields: FIELDS,
    doWork,
};

pub fn run_os(args: &[impl AsRef<std::ffi::OsStr>]) -> ExitCode {
    PROGRAM.run_os(args)
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[std::ffi::OsString]) -> ExitCode {
    PROGRAM.run_worker_os(env, args)
}

fn site(line: i32) -> Site {
    Site::new(OWNER, "doWork", "GatherNormalArtifactData.java", line)
}

fn doWork(env: &mut JNIEnv, options: &Options) -> HtsResult<&'static str> {
    let output = file(env, options.output.as_deref().expect("required output"))?;
    let result = (|| {
        // Upstream opens the output before trying to open any of the inputs.
        let path = file_to_path(env, &output)?;
        let mut writer = NormalArtifactWriter::new(env, &path)?;
        let body = options.input.iter().try_for_each(|name| {
            env.with_local_frame(16, |env| -> HtsResult<()> {
                let input = file(env, name)?;
                let records = NormalArtifactRecord::readFromFile(env, &input)
                    .map_err(|e| at(e, &[site(36)]))?;
                writer
                    .writeAllRecords(env, &records)
                    .map_err(|e| at(e, &[site(36)]))
            })
        });
        finish(env, body, |env| writer.close(env))
    })();
    translate_io(env, result, &output, "writing to", site(39))?;
    Ok("SUCCESS")
}
