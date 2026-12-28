//! Run the original bundled R scripts through GATK's process controller.
//! Bundled packages are installed locally only when requested with addLibrary.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    r_script_executor_exception::RScriptExecutorException,
    r_script_library::RScriptLibrary,
    script_executor::ScriptExecutor,
    train_variant_annotations_model::TemporaryFiles,
};
use std::path::{Path, PathBuf};

pub struct RScriptExecutor {
    executor: ScriptExecutor,
    libraries: Vec<RScriptLibrary>,
    scriptResources: Vec<(&'static str, &'static [u8])>,
    scriptFiles: Vec<PathBuf>,
    args: Vec<String>,
}

// R creates a package tree under the installation directory. TemporaryFiles
// normally tracks only the individual files written by the Rust caller.
struct InstalledPackages<'a>(&'a Path);

impl Drop for InstalledPackages<'_> {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(self.0);
    }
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
            libraries: Vec::new(),
            scriptResources: Vec::new(),
            scriptFiles: Vec::new(),
            args: Vec::new(),
        }
    }

    /// RScriptExecutor(boolean ensureExecutableExists).
    pub fn withExecutableCheck(ensureExecutableExists: bool) -> HtsResult<Self> {
        let executor = Self::new();
        if ensureExecutableExists && !executor.externalExecutableExists() {
            return Err(executor.executor.executableMissing());
        }
        Ok(executor)
    }

    pub fn setIgnoreExceptions(&mut self, ignore: bool) {
        self.executor.setIgnoreExceptions(ignore);
    }

    pub fn addLibrary(&mut self, library: RScriptLibrary) {
        self.libraries.push(library);
    }

    pub fn addScript(&mut self, name: &'static str, resource: &'static [u8]) {
        self.scriptResources.push((name, resource));
    }

    pub fn externalExecutableExists(&self) -> bool {
        self.executor.externalExecutableExists()
    }

    // Argument of Java addScript(File). VQSR supplies its just-written plot script.
    pub fn addScriptFile(&mut self, script: &Path) {
        self.scriptFiles.push(script.to_owned());
    }

    pub fn addArgs(&mut self, args: impl IntoIterator<Item = String>) {
        self.args.extend(args);
    }

    pub fn getApproximateCommandLine(&self) -> String {
        let mut command = String::from("Rscript");
        for (name, _) in &self.scriptResources {
            command.push_str(" (resource)");
            command.push_str(name);
        }
        for file in &self.scriptFiles {
            command.push(' ');
            let absolute = std::path::absolute(file);
            command.push_str(&absolute.as_ref().unwrap_or(file).to_string_lossy());
        }
        for arg in &self.args {
            command.push(' ');
            command.push_str(arg);
        }
        command
    }

    pub fn getScriptException(&self, message: String) -> RScriptExecutorException {
        RScriptExecutorException::new(message)
    }

    pub fn exec(&mut self, tmp: Option<&Path>) -> HtsResult<bool> {
        match self.execWithLibraries(tmp) {
            // Java catches GATKException, not the unrelated UserException.
            Err(failure) if self.executor.ignoreExceptions && failure.0 == 3 => {
                eprintln!("{}", failure.1);
                Ok(false)
            }
            result => result,
        }
    }

    fn execWithLibraries(&mut self, tmp: Option<&Path>) -> HtsResult<bool> {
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
        // A custom temporary root applies to File.createTempFile for scripts,
        // while the library source directory uses Files.createTempDirectory.
        let sources = if tmp.is_some() && !self.libraries.is_empty() {
            Some(TemporaryFiles::createTempDirectory(None, |id| {
                let nonce = ((std::process::id() as u64) << 32) | id;
                format!("RlibSources.{nonce}")
            })?)
        } else {
            None
        };
        let sourceDir = sources.as_ref().unwrap_or(&files).directory();
        let archives = self.libraries.iter()
            .map(|library| library.writeLibraryToTempFile(sourceDir))
            .collect::<HtsResult<Vec<_>>>()?;
        let _cleanup = (!archives.is_empty()).then(|| InstalledPackages(installed.directory()));
        if !archives.is_empty() {
            let paths = archives.iter()
                .map(|archive| literal(archive.as_ref()))
                .collect::<HtsResult<Vec<_>>>()?;
            expression.push_str("install.packages(pkgs=c('");
            expression.push_str(&paths.join("', '"));
            expression.push_str(concat!(
                "'), lib=tempLibDir, repos=NULL, type='source', ",
                "INSTALL_opts=c('--no-libs', '--no-data', '--no-help', '--no-demo', '--no-exec'));"
            ));
            for library in &self.libraries {
                expression.push_str(&format!(
                    "library('{}', lib.loc=tempLibDir);", library.getLibraryName()
                ));
            }
        }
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
