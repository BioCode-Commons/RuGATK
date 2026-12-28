//! GATK's interactive Python transport. Commands go through stdin and data
//! batches use a separate FIFO, with one acknowledgment outstanding at a time.
#![allow(non_snake_case)]

use crate::{
    asynchronous_stream_writer::{AsynchronousStreamWriter, CompletedBatch},
    failure::{Failure, HtsResult},
    process_controller_base::{gatk, ioReason},
    process_settings::ProcessSettings,
    python_executor_base::{PythonExecutableName, PythonExecutorBase},
    python_script_executor::PythonScriptExecutor,
    python_script_executor_exception::PythonScriptExecutorException,
    streaming_process_controller::{StreamingProcessController, StreamingProcessOutput},
};
use std::{
    fs::OpenOptions,
    path::{Path, PathBuf},
    process::Child,
};

const PYTHON_IMPORT_GATK: &str = "from gatktool import tool\n";
const PYTHON_START_PROFILING: &str = "tool.startProfiling()\n";
const PYTHON_TERMINATE_GATK: &str = "tool.terminateGATK()\n";
const PYTHON_CLOSE_DATA_FIFO: &str = "tool.closeDataFIFO()\n";
const PYTHON_SEND_ACK_REQUEST: &str = "tool.sendAck()\n";

fn illegalArgument(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalArgumentException: {message}"))
}

fn missingReceiver(class: &str, method: &str, field: &str) -> Failure {
    Failure(3, format!(
        "java.lang.NullPointerException: Cannot invoke \"org.broadinstitute.hellbender.utils.runtime.{class}.{method}\" because \"this.{field}\" is null"
    ))
}

pub struct StreamingPythonScriptExecutor<T> {
    base: PythonExecutorBase,
    curatedCommandLineArgs: Vec<String>,
    spController: Option<StreamingProcessController<'static>>,
    asyncWriter: Option<AsynchronousStreamWriter<T>>,
    profileResults: Option<PathBuf>,
    isAckRequestOutstanding: bool,
}

impl<T: Send + 'static> StreamingPythonScriptExecutor<T> {
    pub fn new(ensureExecutableExists: bool) -> HtsResult<Self> {
        Self::withExecutable(PythonExecutableName::PYTHON, ensureExecutableExists)
    }

    pub fn withExecutable(
        name: PythonExecutableName,
        ensureExecutableExists: bool,
    ) -> HtsResult<Self> {
        Ok(Self {
            base: PythonExecutorBase::new(name, ensureExecutableExists)?,
            curatedCommandLineArgs: Vec::new(),
            spController: None,
            asyncWriter: None,
            profileResults: None,
            isAckRequestOutstanding: false,
        })
    }

    pub fn start(&mut self, pythonProcessArgs: &[String]) -> HtsResult<bool> {
        self.startWithOptions(pythonProcessArgs, false, None)
    }

    pub fn startWithOptions(
        &mut self,
        pythonProcessArgs: &[String],
        enableJournaling: bool,
        profileResults: Option<&Path>,
    ) -> HtsResult<bool> {
        // GATK probes the default interpreter before creating either FIFO.
        // Preserve the original import error without running the probe twice.
        PythonScriptExecutor::checkPythonEnvironmentForPackageWithCause("gatktool")?;
        self.profileResults = profileResults.map(Path::to_owned);
        let mut args = Vec::with_capacity(3 + pythonProcessArgs.len());
        args.push(self.base.externalScriptExecutableName.to_owned());
        args.push("-u".into());
        args.push("-i".into());
        args.extend_from_slice(pythonProcessArgs);
        self.curatedCommandLineArgs.extend_from_slice(&args);
        let mut settings = ProcessSettings::fromOwnedCommand(args);
        settings.getStdoutSettings().setBufferSize(-1);
        settings.getStderrSettings().setBufferSize(-1);
        // As in Java the controller is visible to cleanup as soon as its
        // constructor succeeds, even if starting the process or FIFO fails.
        let controller = StreamingProcessController::withJournaling(settings, enableJournaling)?;
        let fifo = self.spController.insert(controller).start()?;
        self.initializeTool(&fifo)?;
        Ok(true)
    }

    fn controller(&mut self, method: &str) -> HtsResult<&mut StreamingProcessController<'static>> {
        self.spController.as_mut().ok_or_else(||
            missingReceiver("StreamingProcessController", method, "spController")
        )
    }

    fn writeProcessInput(&mut self, line: &str) -> HtsResult<()> {
        self.controller("writeProcessInput(String)")?.writeProcessInput(line)
    }

    pub fn sendSynchronousCommand(&mut self, line: &str) -> HtsResult<StreamingProcessOutput> {
        if !line.ends_with('\n') {
            return Err(illegalArgument(concat!(
                "Python commands must be newline-terminated in order to be executed. ",
                "Indented Python code blocks must be terminated with additional newlines"
            )));
        }
        self.writeProcessInput(line)?;
        self.sendAckRequest()?;
        self.waitForAck()
    }

    pub fn sendAsynchronousCommand(&mut self, line: &str) -> HtsResult<()> {
        if !line.ends_with('\n') {
            return Err(illegalArgument("Python commands must be newline-terminated"));
        }
        self.writeProcessInput(line)?;
        self.sendAckRequest()
    }

    pub fn waitForAck(&mut self) -> HtsResult<StreamingProcessOutput> {
        if !self.isAckRequestOutstanding {
            return Err(gatk("No ack request is outstanding. An ack request must be issued first"));
        }
        let result = self.controller("waitForAck()")?.waitForAck()?;
        self.isAckRequestOutstanding = false;
        let output = self.getAccumulatedOutput()?;
        if !result.isPositiveAck() {
            return Err(PythonScriptExecutorException::new(format!(
                "A nack was received from the Python process (most likely caused by a raised exception caused by): {}",
                result.getDisplayMessage()
            )).into());
        }
        Ok(output)
    }

    pub fn getApproximateCommandLine(&self) -> String {
        self.curatedCommandLineArgs.join(" ")
    }

    pub fn initStreamWriter(
        &mut self,
        itemSerializer: impl Fn(T) -> Vec<u8> + Send + Sync + 'static,
    ) -> HtsResult<()> {
        let fifo = self.controller("createDataFIFO()")?.createDataFIFO()?;
        self.sendAsynchronousCommand(&format!("tool.initializeDataFIFO('{}')\n", fifo.display()))?;
        let stream = OpenOptions::new().write(true).open(&fifo).map_err(|error| {
            let mut failure = gatk("Failure opening FIFO for writing");
            failure.2 = Some(format!(
                "Caused by: java.io.FileNotFoundException: {} ({})", fifo.display(), ioReason(&error)
            ));
            failure
        })?;
        // The asynchronous writer owns the FIFO descriptor until terminate.
        self.asyncWriter = Some(self.controller("getAsynchronousStreamWriter(java.io.OutputStream, java.util.function.Function)")?
            .getAsynchronousStreamWriter(stream, itemSerializer));
        self.waitForAck()?;
        Ok(())
    }

    pub fn startBatchWrite(
        &mut self,
        pythonCommand: &str,
        batchList: impl Into<Option<Vec<T>>>,
    ) -> HtsResult<()> {
        let batchList = batchList.into().ok_or_else(|| illegalArgument("Null object is not allowed here."))?;
        if batchList.is_empty() {
            return Err(illegalArgument("The collection is empty: collection must not be null or empty."));
        }
        self.sendAsynchronousCommand(pythonCommand)?;
        self.writer("startBatchWrite(java.util.List)")?.startBatchWrite(batchList)
    }

    fn writer(&mut self, method: &str) -> HtsResult<&mut AsynchronousStreamWriter<T>> {
        self.asyncWriter.as_mut().ok_or_else(||
            missingReceiver("AsynchronousStreamWriter", method, "asyncWriter")
        )
    }

    pub fn waitForPreviousBatchCompletion(&mut self) -> HtsResult<Option<CompletedBatch>> {
        self.waitForAck()?;
        self.writer("waitForPreviousBatchCompletion()")?.waitForPreviousBatchCompletion()
    }

    pub fn getProcess(&mut self) -> Option<&mut Child> {
        self.spController.as_mut().and_then(StreamingProcessController::getProcess)
    }

    pub fn terminate(&mut self) -> HtsResult<()> {
        if let Some(path) = &self.profileResults {
            let absolute = std::path::absolute(path).map_err(gatk)?;
            let line = format!("tool.endProfiling('{}')\n", absolute.display());
            self.writeProcessInput(&line)?;
            self.sendAckRequest()?;
            self.waitForAck()?;
        }
        if let Some(writer) = &mut self.asyncWriter {
            if !writer.terminate() {
                return Err(gatk("failed to close asyncWriter"));
            }
            self.writeProcessInput(PYTHON_CLOSE_DATA_FIFO)?;
            self.sendAckRequest()?;
            self.waitForAck()?;
            self.asyncWriter.take();
        }
        let controller = self.controller("writeProcessInput(String)")?;
        controller.writeProcessInput(PYTHON_TERMINATE_GATK)?;
        controller.terminate()
    }

    pub fn getAccumulatedOutput(&mut self) -> HtsResult<StreamingProcessOutput> {
        self.controller("getProcessOutput()")?.getProcessOutput()
    }

    fn initializeTool(&mut self, fifo: &Path) -> HtsResult<()> {
        self.writeProcessInput(PYTHON_IMPORT_GATK)?;
        self.writeProcessInput(&format!("tool.initializeGATK('{}')\n", fifo.display()))?;
        self.sendAckRequest()?;
        self.controller("openAckFIFOForRead()")?.openAckFIFOForRead()?;
        self.waitForAck()?;
        if self.profileResults.is_some() {
            self.writeProcessInput(PYTHON_START_PROFILING)?;
            self.sendAckRequest()?;
            self.waitForAck()?;
        }
        Ok(())
    }

    fn sendAckRequest(&mut self) -> HtsResult<()> {
        if self.isAckRequestOutstanding {
            return Err(gatk(concat!(
                "An ack request is already outstanding. The previous ack request must be retrieved",
                " before a new ack request can be issued"
            )));
        }
        self.writeProcessInput(PYTHON_SEND_ACK_REQUEST)?;
        self.isAckRequestOutstanding = true;
        Ok(())
    }
}
