//! Run the original bundled R scripts through GATK's process controller.
//! The embedded resources use the caller's installed R packages.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    r_script_executor_exception::RScriptExecutorException,
    script_executor::ScriptExecutor,
    train_variant_annotations_model::TemporaryFiles,
};
use std::path::{Path, PathBuf};

pub struct RScriptExecutor {
    executor: ScriptExecutor,
    scriptResources: Vec<(&'static str, &'static [u8])>,
    scriptFiles: Vec<PathBuf>,
    args: Vec<String>,
}

fn literal(path: &Path) -> HtsResult<String> {
    let value = path.to_str().ok_or("Invalid R script path")?;
    Ok(value.replace('\\', "\\\\").replace('\'', "\\'"))
}

impl RScriptExecutor {
    pub(crate) fn messageOnly(failure: Failure) -> Failure {
        match failure.1.split_once(": ") {
            Some((name, text)) if name.starts_with("org.broadinstitute.hellbender.exceptions.UserException$") => {
                Failure(failure.0, text.to_owned())
            }
            _ => failure,
        }
    }

    pub fn checkIfRunningInGatkLiteDocker() -> HtsResult<()> {
        ScriptExecutor::checkIfRunningInGatkLiteDocker(concat!(
            "It appears that you are running the GATK Lite docker image. This is a ",
            "reduced size image which doesn't contain the necessary Python and R ",
            "libraries for some of the tools. If you need to generate plots or run ",
            "tools that are based on Python, please use the full GATK docker image."
        )).map_err(Self::messageOnly)
    }

    pub fn new() -> Self {
        Self {
            executor: ScriptExecutor::new("Rscript"),
            scriptResources: Vec::new(),
            scriptFiles: Vec::new(),
            args: Vec::new(),
        }
    }

    pub fn addScript(&mut self, name: &'static str, resource: &'static [u8]) {
        self.scriptResources.push((name, resource));
    }

    pub(crate) fn externalExecutableExists(&self) -> bool {
        self.executor.externalExecutableExists()
    }

    // Argument of Java addScript(File). VQSR supplies its just-written plot script.
    pub(crate) fn addScriptFile(&mut self, script: &Path) {
        self.scriptFiles.push(script.to_owned());
    }

    pub fn addArgs(&mut self, args: impl IntoIterator<Item = String>) {
        self.args.extend(args);
    }

    pub fn getScriptException(&self, message: String) -> RScriptExecutorException {
        RScriptExecutorException::new(message)
    }

    pub fn exec(&mut self, tmp: Option<&Path>) -> HtsResult<bool> {
        // Files.createTempDirectory uses the startup temporary root. Script
        // files use File.createTempFile, which observes the CLI --tmp-dir.
        let installed = TemporaryFiles::createTempDirectory(None, |id| {
            let nonce = ((std::process::id() as u64) << 32) | id;
            format!("Rlib.{nonce}")
        })?;
        let mut files = TemporaryFiles::createTempDirectory(tmp, |id| {
            let nonce = ((std::process::id() as u64) << 32) | id;
            format!("RlibSources.{nonce}")
        })?;
        let mut expression = format!("tempLibDir = '{}';", literal(installed.directory())?);
        for (name, script) in &self.scriptResources {
            let stem = Path::new(name).file_stem().and_then(|s| s.to_str())
                .ok_or("Invalid R resource name")?;
            let path = files.writeTempResource(&format!("{stem}."), ".R", script)?;
            let path = std::path::absolute(path).map_err(|e| RScriptExecutorException::new(e.to_string()))?;
            expression.push_str(&format!("source('{}');", literal(&path)?));
        }
        for script in &self.scriptFiles {
            let path = std::path::absolute(script)
                .map_err(|e| RScriptExecutorException::new(e.to_string()))?;
            expression.push_str(&format!("source('{}');", literal(&path)?));
        }
        let name = self.executor.externalScriptExecutableName;
        self.executor.commandLineArgs = vec![name.into(), "-e".into(), expression];
        // Only script paths enter the expression. Pass sample names and
        // user arguments as individual process arguments, without a shell.
        self.executor.commandLineArgs.extend(self.args.iter().cloned());
        let Some(output) = self.executor.executeCuratedArgsAndGetOutput()? else {
            return Ok(false);
        };
        if output.getExitValue() != 0 {
            let message = self.executor.getExceptionMessageFromScriptError(&output);
            return Err(self.getScriptException(message).into());
        }
        Ok(true)
    }
}

impl Default for RScriptExecutor {
    fn default() -> Self {
        Self::new()
    }
}
