//! The interpreter receives a list of arguments without a shell.
//! Read stdout and stderr concurrently using the GATK buffer sizes.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    process_controller::ProcessController,
    process_output::ProcessOutput,
    process_settings::ProcessSettings,
};
use std::path::PathBuf;
pub const GATK_LITE_DOCKER_ENV_VAR: &str = "IN_GATKLITE_DOCKER";
pub struct ScriptExecutor {
    pub(crate) externalScriptExecutableName: &'static str,
    externalScriptExecutablePath: Option<PathBuf>,
    pub(crate) ignoreExceptions: bool,
    pub(crate) commandLineArgs: Vec<String>,
    debug: bool,
}
impl ScriptExecutor {
    pub fn new(name: &'static str) -> Self {
        let path = std::env::var_os("PATH").or_else(|| std::env::var_os("path"));
        let executable = path.as_deref().and_then(|p| {
            std::env::split_paths(p)
                .filter(|dir| !dir.as_os_str().is_empty())
                .map(|dir| dir.join(name))
                .find(|file| file.exists())
        });
        Self {
            externalScriptExecutableName: name,
            externalScriptExecutablePath: executable,
            ignoreExceptions: false,
            commandLineArgs: Vec::new(),
            debug: false,
        }
    }
    pub fn setDebug(&mut self, on: bool) {
        self.debug = on;
    }
    pub fn externalExecutableExists(&self) -> bool {
        self.externalScriptExecutablePath.is_some()
    }
    pub fn setIgnoreExceptions(&mut self, ignoreExceptions: bool) {
        self.ignoreExceptions = ignoreExceptions;
    }
    pub fn getApproximateCommandLine(&self) -> String {
        self.commandLineArgs.join(" ")
    }
    pub fn executableMissing(&self) -> Failure {
        let name = self.externalScriptExecutableName;
        Failure(2,format!("org.broadinstitute.hellbender.exceptions.UserException$CannotExecuteScript: Unable to execute {name} command: Please add the {name} directory to your environment ${{PATH}}"))
    }
    pub fn getExceptionMessageFromScriptError(&self, p: &ProcessOutput) -> String {
        format!(
            "\n{} exited with {}\nCommand Line: {}{}",
            self.externalScriptExecutableName,
            p.getExitValue(),
            self.getApproximateCommandLine(),
            p.getStatusSummary(!self.debug)
        )
    }
    pub fn executeCuratedArgsAndGetOutput(&self) -> HtsResult<Option<ProcessOutput>> {
        if !self.externalExecutableExists() {
            if self.ignoreExceptions {
                eprintln!("Skipping: {}", self.getApproximateCommandLine());
                return Ok(None);
            }
            return Err(self.executableMissing());
        }
        let mut settings = ProcessSettings::new(&self.commandLineArgs);
        if self.debug {
            settings.getStdoutSettings().printStandard(true);
            settings.getStderrSettings().printStandard(true);
        } else {
            settings.getStdoutSettings().setBufferSize(8192);
            settings.getStderrSettings().setBufferSize(8192);
        }
        ProcessController::getThreadLocal()
            .exec(&settings)
            .map(Some)
    }
    pub fn checkIfRunningInGatkLiteDocker(errorMessage: &str) -> HtsResult<()> {
        if std::env::var(GATK_LITE_DOCKER_ENV_VAR).is_ok_and(|v| v.eq_ignore_ascii_case("true")) {
            Err(Failure(2,format!("org.broadinstitute.hellbender.exceptions.UserException$NotAvailableInGatkLiteDocker: {errorMessage}")))
        } else {
            Ok(())
        }
    }
}
