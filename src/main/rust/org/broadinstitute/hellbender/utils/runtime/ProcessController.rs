//! Synchronous GATK process execution. Drain both pipes concurrently,
//! including while stdin is being supplied by the caller.
#![allow(non_snake_case)]
use crate::{
    captured_stream_output::OutputCapture,
    failure::HtsResult,
    process_controller_base::{badInput, gatk, ProcessControllerBase},
    process_output::ProcessOutput,
    process_settings::ProcessSettings,
    stream_location::StreamLocation,
};
use std::{
    fs::File,
    io::{self, Write},
    process::ChildStdin,
    rc::Rc,
    thread,
};
pub struct ProcessController {
    base: ProcessControllerBase,
}
thread_local! {static THREAD_PROCESS_CONTROLLER:Rc<ProcessController>=Rc::new(ProcessController::new());}
impl Default for ProcessController {
    fn default() -> Self {
        Self::new()
    }
}
fn sendInput(settings: &ProcessSettings<'_>, mut stdin: ChildStdin) -> HtsResult<()> {
    let src = &settings.stdinSettings;
    let failed = |_: io::Error| {
        gatk(format!(
            "Error writing to stdin on command: {}",
            settings.getCommandString()
        ))
    };
    for location in src.getStreamLocations() {
        match location {
            StreamLocation::Buffer => stdin
                .write_all(src.getInputBuffer().unwrap())
                .map_err(failed)?,
            StreamLocation::File => {
                let file = src.getInputFile().unwrap();
                let mut input = File::open(file).map_err(|e| badInput(file, &e))?;
                io::copy(&mut input, &mut stdin).map_err(failed)?;
            }
            StreamLocation::Standard => {
                io::copy(&mut io::stdin().lock(), &mut stdin).map_err(failed)?;
            }
        }
    }
    stdin.flush().map_err(failed)
}
impl ProcessController {
    pub fn new() -> Self {
        Self {
            base: ProcessControllerBase::new(),
        }
    }
    pub fn getThreadLocal() -> Rc<Self> {
        THREAD_PROCESS_CONTROLLER.with(Rc::clone)
    }
    pub fn execCommand(command: &[String]) -> HtsResult<i32> {
        Ok(Self::getThreadLocal()
            .exec(&ProcessSettings::new(command))?
            .getExitValue())
    }
    pub fn exec(&self, settings: &ProcessSettings<'_>) -> HtsResult<ProcessOutput> {
        let mut run = self.base.launchProcess(settings)?;
        let out = OutputCapture::new(&settings.stdoutSettings)?;
        let err = OutputCapture::new(&settings.stderrSettings)?;
        let stdout = run.stdout.take().unwrap();
        let stderr = run.stderr.take().unwrap();
        let stdin = run.child.stdin.take().unwrap();
        let (out, err) = thread::scope(|scope| -> HtsResult<_> {
            let create = |e: io::Error| gatk(e);
            let failure = |_| gatk("Execution exception during process output retrieval");
            let drain = thread::Builder::new()
                .spawn_scoped(scope, move || err.call(stderr, &mut io::stderr()))
                .map_err(create)?;
            let source = if settings.stdinSettings.getStreamLocations().is_empty() {
                drop(stdin);
                None
            } else {
                Some(
                    thread::Builder::new()
                        .spawn_scoped(scope, move || sendInput(settings, stdin))
                        .map_err(create)?,
                )
            };
            let out = out.call(stdout, &mut io::stdout());
            if let Some(writer) = source {
                writer.join().map_err(failure)??;
            }
            Ok((out, drain.join().map_err(failure)?))
        })?;
        let status = run.child.wait().map_err(gatk)?;
        #[cfg(unix)]
        let code = {
            use std::os::unix::process::ExitStatusExt;
            status
                .code()
                .unwrap_or_else(|| 128 + status.signal().unwrap_or(0))
        };
        #[cfg(not(unix))]
        let code = status.code().unwrap_or(1);
        Ok(ProcessOutput::new(code, out, err))
    }
}
