//! GATK 4.7.0.0 diagnostics for CRAM, CRAI, and BAI files.
#![allow(non_snake_case)]
use crate::command_line_program::{self as program, Argument, Cardinality, ScalarCommand};
use crate::java_stack_trace::{AtJavaSite, Site};
use crate::reference_types::{exception_if, Failure, HtsResult};
use jni::{objects::{GlobalRef, JObject}, JNIEnv};
use std::{ffi::OsString, process::ExitCode};

#[path = "filediagnostics/BAIAnalyzer.rs"]
mod bai_analyzer;
#[path = "filediagnostics/CRAIAnalyzer.rs"]
mod crai_analyzer;
#[path = "filediagnostics/CRAMAnalyzer.rs"]
mod cram_analyzer;
#[path = "filediagnostics/HTSAnalyzer.rs"]
mod hts_analyzer;
#[path = "filediagnostics/HTSAnalyzerFactory.rs"]
mod hts_analyzer_factory;
use hts_analyzer::HTSAnalyzer;

const FIELDS: &[Argument] = &[
    Argument {
        name: "input",
        short: "I",
        kind: "GATKPath",
        doc: "Input path for diagnostics",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "output",
        short: "O",
        kind: "GATKPath",
        doc: "Outut file for diagnostics (must be a local file)",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "count-limit",
        short: "count-limit",
        kind: "Long",
        doc: "Limit on how much output to emit (.cram only)",
        cardinality: Cardinality::ReleaseDefault("1000"),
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

struct PrintFileDiagnostics {
    inputPath: Option<Option<GlobalRef>>,
    outputPath: Option<Option<GlobalRef>>,
    countLimit: i64,
}
impl Default for PrintFileDiagnostics {
    fn default() -> Self {
        Self {
            inputPath: None,
            outputPath: None,
            countLimit: 1000,
        }
    }
}
fn site(method: &'static str, line: i32) -> Site {
    Site::new(
        PrintFileDiagnostics::OWNER,
        method,
        "PrintFileDiagnostics.java",
        line,
    )
}
impl ScalarCommand for PrintFileDiagnostics {
    const TOOL: &'static str = "PrintFileDiagnostics";
    const OWNER: &'static str = "org.broadinstitute.hellbender.tools.PrintFileDiagnostics";
    const EXPERIMENTAL: bool = true;
    const SUMMARY: &'static str = "Print diagnostic information about a genomics file to stdout";
    const FIELDS: &'static [Argument] = FIELDS;
    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, value: Option<String>) -> HtsResult<()> {
        match field.name {
            "count-limit" => {
                let raw = value.as_deref().unwrap_or("null");
                let val = env.new_string(raw)?;
                self.countLimit = match env.call_static_method(
                    "java/lang/Long",
                    "parseLong",
                    "(Ljava/lang/String;)J",
                    &[(&val).into()],
                ) {
                    Ok(v) => v.j()?,
                    Err(e) => {
                        if exception_if(env, "java/lang/NumberFormatException")?.is_some() {
                            return Err(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing 'Long' from the string '{raw}'.",field.name)));
                        }
                        return Err(e.into());
                    }
                }
            }
            _ => unreachable!("undeclared diagnostic argument"),
        }
        Ok(())
    }
    fn bind_path(
        &mut self,
        _: &mut JNIEnv,
        field: &Argument,
        _: Option<String>,
        path: Option<GlobalRef>,
    ) -> HtsResult<()> {
        match field.name {
            "input" => self.inputPath = Some(path),
            "output" => self.outputPath = Some(path),
            _ => unreachable!("undeclared diagnostic path"),
        }
        Ok(())
    }
    fn validate(&self) -> HtsResult<()> {
        for (name, val) in [("input", &self.inputPath), ("output", &self.outputPath)] {
            if val.is_none() {
                return Err(Failure(
                    1,
                    format!("Argument {name} was missing: Argument '{name}' is required"),
                ));
            }
        }
        Ok(())
    }
    fn execute(&mut self, env: &mut JNIEnv) -> HtsResult<Option<i32>> {
        program::toolInfo(env, Self::OWNER, "Initializing engine")?;
        let mut analyzer = None;
        let result = (|| {
            analyzer = Some(
                self.onStartup(env)
                    .map_err(|e| program::runToolException(env, e, 148))?,
            );
            program::toolInfo(env, Self::OWNER, "Done initializing engine")?;
            Self::doWork(env, analyzer.as_mut().expect("initialized"))
                .map_err(|e| program::runToolException(env, e, 150))
        })();
        let shutdown = program::toolInfo(env, Self::OWNER, "Shutting down engine")
            .and_then(|_| Self::onShutdown(env, analyzer))
            .map_err(|e| program::runToolException(env, e, 151));
        result.and(shutdown).map(|()| Some(0))
    }
}
impl PrintFileDiagnostics {
    fn onStartup<'j>(&self, env: &mut JNIEnv<'j>) -> HtsResult<HTSAnalyzer<'j>> {
        hts_analyzer_factory::getFileAnalyzer(
            env,
            self.inputPath.as_ref().and_then(Option::as_ref),
            self.outputPath.as_ref().and_then(Option::as_ref),
            self.countLimit,
        )
        .at(env, site("onStartup", 57))
    }
    fn doWork(env: &mut JNIEnv, analyzer: &mut HTSAnalyzer) -> HtsResult<()> {
        analyzer.analyze(env).at(env, site("doWork", 62))
    }
    fn onShutdown(env: &mut JNIEnv, analyzer: Option<HTSAnalyzer>) -> HtsResult<()> {
        if let Some(analyzer) = analyzer {
            let result = analyzer.close(env);
            return hts_analyzer::wrap(
                env,
                result,
                "java/lang/Exception",
                "java/lang/RuntimeException",
                site("onShutdown", 72),
            );
        }
        Ok(())
    }
}
pub fn run_os(args: &[OsString]) -> ExitCode {
    match crate::htsjdk_io::variant_command().and_then(|mut worker| {
        worker
            .arg(PrintFileDiagnostics::TOOL)
            .args(args)
            .status()
            .map_err(|e| e.to_string())
    }) {
        Ok(status) => ExitCode::from(status.code().and_then(|v| v.try_into().ok()).unwrap_or(1)),
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}

pub fn run_worker_os(env: &mut JNIEnv, args: &[OsString]) -> ExitCode {
    program::runScalarCommand::<PrintFileDiagnostics>(env, args)
}
