//! File-based Python execution used by the two annotation adapters.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    process_output::ProcessOutput,
    python_executor_base::{PythonExecutableName, PythonExecutorBase, PYTHON_EXTENSION},
};
pub struct PythonScriptExecutor(PythonExecutorBase);
impl std::ops::Deref for PythonScriptExecutor {
    type Target = PythonExecutorBase;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl std::ops::DerefMut for PythonScriptExecutor {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
impl PythonScriptExecutor {
    pub fn new(ensureExecutableExists: bool) -> HtsResult<Self> {
        Self::withExecutable(PythonExecutableName::PYTHON, ensureExecutableExists)
    }
    pub fn withExecutable(name: PythonExecutableName, ensure: bool) -> HtsResult<Self> {
        PythonExecutorBase::new(name, ensure).map(Self)
    }
    fn validateAndBuildCommand(
        scriptName: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<Vec<String>> {
        if !scriptName.ends_with(PYTHON_EXTENSION) {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: Python script name ({scriptName}) must end with \"{PYTHON_EXTENSION}\"")));
        }
        let mut args = Vec::with_capacity(pythonProcessArgs.len() + scriptArgs.len() + 1);
        args.extend_from_slice(pythonProcessArgs);
        args.push(scriptName.to_owned());
        args.extend_from_slice(scriptArgs);
        Ok(args)
    }
    fn composeCuratedCommandArgs(&mut self, rawArgs: Vec<String>) {
        let name = self.externalScriptExecutableName;
        self.commandLineArgs.clear();
        self.commandLineArgs.push(name.into());
        self.commandLineArgs.extend(rawArgs);
    }
    pub fn executeArgsAndGetOutput(
        &mut self,
        args: Vec<String>,
    ) -> HtsResult<Option<ProcessOutput>> {
        self.composeCuratedCommandArgs(args);
        self.executeCuratedArgsAndGetOutput()
    }
    pub fn executeArgs(&mut self, args: Vec<String>) -> HtsResult<bool> {
        let result = self.executeArgsAndGetOutput(args).and_then(|po| match po {
            None => Ok(false),
            Some(p) if p.getExitValue() == 0 => Ok(true),
            Some(p) => Err(self.getScriptException(self.getExceptionMessageFromScriptError(&p))),
        });
        match result {
            Err(e) if self.ignoreExceptions => {
                eprintln!("{e}");
                Ok(false)
            }
            other => other,
        }
    }
    pub fn executeScriptAndGetOutput(
        &mut self,
        scriptName: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<Option<ProcessOutput>> {
        self.executeArgsAndGetOutput(Self::validateAndBuildCommand(
            scriptName,
            pythonProcessArgs,
            scriptArgs,
        )?)
    }
    pub fn executeScript(
        &mut self,
        scriptName: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<bool> {
        self.executeArgs(Self::validateAndBuildCommand(
            scriptName,
            pythonProcessArgs,
            scriptArgs,
        )?)
    }
    pub fn executeCommand(
        &mut self,
        command: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<bool> {
        self.executeInline("-c", command, pythonProcessArgs, scriptArgs)
    }
    pub fn executeModule(
        &mut self,
        module: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<bool> {
        if module.ends_with(PYTHON_EXTENSION) {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: \"{PYTHON_EXTENSION}\" suffix should not be included to run a Python module")));
        }
        self.executeInline("-m", module, pythonProcessArgs, scriptArgs)
    }
    fn executeInline(
        &mut self,
        mode: &str,
        value: &str,
        pythonProcessArgs: &[String],
        scriptArgs: &[String],
    ) -> HtsResult<bool> {
        let mut args = pythonProcessArgs.to_vec();
        args.push(mode.to_owned());
        args.push(value.to_owned());
        args.extend_from_slice(scriptArgs);
        self.executeArgs(args)
    }
    pub fn checkPythonEnvironmentForPackage(packageName: &str) -> HtsResult<()> {
        Self::checkPackageImport(packageName, false)
    }

    /// NVScoreVariants surfaces the failed import through the exception chain.
    /// Capture that same Python process's diagnostics without repeating the import.
    pub(crate) fn checkPythonEnvironmentForPackageWithCause(packageName: &str) -> HtsResult<()> {
        Self::checkPackageImport(packageName, true)
    }

    fn checkPackageImport(packageName: &str, includeCause: bool) -> HtsResult<()> {
        let mut runner = Self::new(true)?;
        let cause = match runner.executeCommand(&format!("import {packageName}\n"), &[], &[]) {
            Ok(true) => return Ok(()),
            Err(e) if !e.1.starts_with("org.broadinstitute.hellbender.utils.python.PythonScriptExecutorException:") => return Err(e),
            Err(e) if includeCause => Some(e.1),
            _ => None,
        };
        let mut message = format!("java.lang.RuntimeException: A required Python package (\"{packageName}\") could not be imported into the Python environment. This tool requires that the GATK Python environment is properly established and activated. Please refer to GATK README.md file for instructions on setting up the GATK Python environment.");
        if let Some(cause) = cause {
            message.push_str("\nCaused by: ");
            message.push_str(&cause);
        }
        Err(Failure(3, message))
    }
}
