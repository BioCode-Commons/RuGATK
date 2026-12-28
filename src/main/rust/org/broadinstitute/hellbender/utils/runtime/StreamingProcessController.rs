//! Keep a child process alive between commands and synchronize using GATK's
//! acknowledgment and data FIFOs.
#![allow(non_snake_case)]

use crate::{
    asynchronous_stream_writer::AsynchronousStreamWriter,
    captured_stream_output_snapshot::{CapturedStreamOutputSnapshot as Snapshot, SnapshotInput},
    failure::{Failure, HtsResult},
    output_stream_settings::OutputStreamSettings,
    process_controller::ProcessController,
    process_controller_ack_result::ProcessControllerAckResult as Ack,
    process_controller_base::{gatk, ioReason, ProcessControllerBase, ProcessPipe, Running},
    process_output::ProcessOutput,
    process_settings::ProcessSettings,
    stream_output::StreamOutput,
    streaming_tool_constants::*,
    train_variant_annotations_model::TemporaryFiles,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    fs::{self, File, OpenOptions},
    io::{self, BufWriter, Read, Write},
    path::PathBuf,
    process::Child,
    sync::mpsc::{self, Receiver, Sender, TryRecvError},
    thread,
    time::{Duration, Instant},
};

const ACK_FIFO_FILE_NAME: &str = "gatkStreamingControllerAck.fifo";
const DATA_FIFO_FILE_NAME: &str = "gatkStreamingControllerData.fifo";
const REMOTE_PROCESS_TERMINATION_TIMEOUT_SECONDS: u64 = 30;
pub type StreamingProcessOutput = ProcessOutput<Option<Snapshot>>;

fn state(message: &str) -> Failure {
    Failure(3, format!("java.lang.IllegalStateException: {message}"))
}

fn ioFailure(message: impl std::fmt::Display, reason: impl std::fmt::Display) -> Failure {
    let mut failure = gatk(message);
    failure.2 = Some(format!("Caused by: java.io.IOException: {reason}"));
    failure
}

#[cfg(unix)]
fn canWrite(path: &std::path::Path) -> bool {
    use std::ffi::{c_char, c_int, CString};
    use std::os::unix::ffi::OsStrExt;
    unsafe extern "C" {
        fn access(path: *const c_char, mode: c_int) -> c_int;
    }
    const W_OK: c_int = 2;
    let Ok(name) = CString::new(path.as_os_str().as_bytes()) else { return false };
    // SAFETY: name holds a live NUL-terminated path. Checking permission,
    // unlike opening the FIFO for writing, never waits for a peer.
    unsafe { access(name.as_ptr(), W_OK) == 0 }
}

#[cfg(not(unix))]
fn canWrite(path: &std::path::Path) -> bool {
    path.metadata().is_ok_and(|m| !m.permissions().readonly())
}

impl SnapshotInput for ProcessPipe {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<Option<usize>> {
        loop {
            match Read::read(self, buffer) {
                Ok(0) => return Ok(None),
                Ok(n) => return Ok(Some(n)),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
    }

    #[cfg(unix)]
    fn available(&mut self) -> io::Result<usize> {
        use std::os::fd::AsRawFd;
        let fd = match self {
            Self::Shared(s) => s.as_raw_fd(),
            Self::Stdout(s) => s.as_raw_fd(),
            Self::Stderr(s) => s.as_raw_fd(),
            Self::Empty => return Ok(0),
        };
        // Snapshot.read only tests whether available() is nonzero. Query
        // the live pipe without reading ahead or blocking on its next byte.
        #[repr(C)]
        struct PollFd { fd: i32, events: i16, revents: i16 }
        #[cfg(any(target_os = "linux", target_os = "android"))]
        type Count = usize;
        #[cfg(not(any(target_os = "linux", target_os = "android")))]
        type Count = u32;
        unsafe extern "C" {
            fn poll(fds: *mut PollFd, count: Count, timeout: i32) -> i32;
        }
        const POLLIN: i16 = 1;
        let mut item = PollFd { fd, events: POLLIN, revents: 0 };
        loop {
            // SAFETY: item is one initialized pollfd and the process pipe is
            // owned by this reader throughout the nonblocking call.
            if unsafe { poll(&mut item, 1, 0) } >= 0 {
                return Ok(usize::from(item.revents & POLLIN != 0));
            }
            let error = io::Error::last_os_error();
            if error.kind() != io::ErrorKind::Interrupted {
                return Err(error);
            }
        }
    }

    #[cfg(not(unix))]
    fn available(&mut self) -> io::Result<usize> {
        Err(io::ErrorKind::Unsupported.into())
    }
}

/// One blocked read per active stream. A new snapshot is requested only
/// after the preceding one was consumed or explicitly discarded.
enum Listener {
    Active {
        requests: Sender<(Snapshot, ProcessPipe)>,
        ready: Receiver<(Snapshot, ProcessPipe)>,
        // The reader owns the pipe while a capture is pending.
        pipe: Option<ProcessPipe>,
    },
    Completed(Snapshot),
    Cancelled,
}

impl Listener {
    fn new(pipe: ProcessPipe) -> HtsResult<Self> {
        let (requests, jobs) = mpsc::channel::<(Snapshot, ProcessPipe)>();
        let (output, ready) = mpsc::channel();
        thread::Builder::new()
            .name("GATKProcessController".into())
            .spawn(move || {
                for (mut capture, mut pipe) in jobs {
                    if let Err(error) = capture.read(&mut pipe) {
                        eprintln!("Error reading process output: {error}");
                    }
                    if output.send((capture, pipe)).is_err() {
                        break;
                    }
                }
            })
            .map_err(gatk)?;
        Ok(Self::Active { requests, ready, pipe: Some(pipe) })
    }

    fn start(
        listener: &mut Option<Self>,
        stream: &mut Option<ProcessPipe>,
        settings: &OutputStreamSettings,
    ) -> HtsResult<()> {
        if !matches!(listener, None | Some(Self::Active { pipe: Some(_), .. })) {
            return Ok(());
        }
        let snapshot = Snapshot::new(settings)?;
        if listener.is_none() {
            let pipe = stream.take().ok_or_else(|| state("Process stream is closed"))?;
            *listener = Some(Self::new(pipe)?);
        }
        let Some(Self::Active { requests, pipe, .. }) = listener else { unreachable!() };
        requests.send((snapshot, pipe.take().unwrap()))
            .map_err(|_| gatk("Process output listener stopped"))?;
        Ok(())
    }

    fn cancelPending(listener: &mut Option<Self>, stream: &mut Option<ProcessPipe>) {
        let Some(Self::Active { ready, pipe, .. }) = listener else { return };
        // Java leaves completed futures readable and cancels only unfinished
        // ones. Release the worker without waiting for any further output.
        *listener = if let Some(idle) = pipe.take() {
            *stream = Some(idle);
            None
        } else {
            match ready.try_recv() {
                Ok((snapshot, source)) => {
                    *stream = Some(source);
                    Some(Self::Completed(snapshot))
                }
                Err(TryRecvError::Empty) => Some(Self::Cancelled),
                Err(TryRecvError::Disconnected) => return,
            }
        };
    }
}

pub struct StreamingProcessController<'a> {
    settings: ProcessSettings<'a>,
    base: ProcessControllerBase,
    process: Option<Running>,
    stdOutFuture: Option<Listener>,
    stdErrFuture: Option<Listener>,
    fifoTempDir: Option<TemporaryFiles>,
    ackFIFOFile: Option<PathBuf>,
    dataFIFOFile: Option<PathBuf>,
    ackFIFOInputStream: Option<File>,
    ackFuture: bool,
    processJournal: ProcessJournal,
}

impl<'a> StreamingProcessController<'a> {
    pub fn new(settings: ProcessSettings<'a>) -> Self {
        Self {
            settings,
            base: ProcessControllerBase::new(),
            process: None,
            stdOutFuture: None,
            stdErrFuture: None,
            fifoTempDir: None,
            ackFIFOFile: None,
            dataFIFOFile: None,
            ackFIFOInputStream: None,
            ackFuture: false,
            processJournal: ProcessJournal::default(),
        }
    }

    pub fn withJournaling(settings: ProcessSettings<'a>, enableJournaling: bool) -> HtsResult<Self> {
        let mut controller = Self::new(settings);
        if enableJournaling {
            controller.processJournal.enable(&controller.settings.getCommandString())?;
        }
        Ok(controller)
    }

    pub fn getProcess(&mut self) -> Option<&mut Child> {
        self.process.as_mut().map(|p| &mut p.child)
    }

    pub fn start(&mut self) -> HtsResult<PathBuf> {
        if self.process.is_some() {
            return Err(state("This controller is already running a process"));
        }
        self.process = Some(self.base.launchProcess(&self.settings)?);
        self.startListeners()?;
        self.fifoTempDir = Some(TemporaryFiles::createTempDirectory(None, |id| {
            let nonce = (u64::from(std::process::id()) << 32) | id;
            format!("StreamingProcessController{nonce}")
        }).map_err(|_| gatk("Unable to create temp directory for StreamingProcessController"))?);
        let ack = self.createFIFOFile(ACK_FIFO_FILE_NAME)?;
        self.ackFIFOFile = Some(ack.clone());
        Ok(ack)
    }

    pub fn writeProcessInput(&mut self, line: &str) -> HtsResult<()> {
        for (name, stream) in [("stderr", &mut self.stdErrFuture), ("stdout", &mut self.stdOutFuture)] {
            let stale = Self::drainOutputStream(stream, Some(line))?;
            if let Some(snapshot) = stale {
                if let Err(error) = self.processJournal.writeStale(name, &snapshot) {
                    // Clear a stale future only after logging succeeds. Keep
                    // its original pipe available for the next listener.
                    if let Some(Listener::Active { pipe, .. }) = stream {
                        if let Some(process) = self.process.as_mut() {
                            let source = if name == "stderr" { &mut process.stderr } else { &mut process.stdout };
                            *source = pipe.take();
                        }
                    }
                    *stream = Some(Listener::Completed(snapshot));
                    return Err(error);
                }
            }
        }
        self.startListeners()?;
        let failure = |reason: &str| ioFailure(format!("Error writing ({line}) to stdin on command"), reason);
        let output = self.getProcess().and_then(|p| p.stdin.as_mut())
            .ok_or_else(|| failure("Stream closed"))?;
        output.write_all(line.as_bytes()).and_then(|_| output.flush())
            .map_err(|e| failure(&ioReason(&e)))?;
        self.processJournal.writeOutbound(line)
    }

    fn drainOutputStream(
        listener: &mut Option<Listener>,
        stale: Option<&str>,
    ) -> HtsResult<Option<Snapshot>> {
        let (ready, pipe) = match listener {
            None => return Ok(None),
            Some(Listener::Cancelled) => {
                return Err(Failure(3, "java.util.concurrent.CancellationException".into()));
            }
            Some(Listener::Completed(_)) => {
                let Some(Listener::Completed(snapshot)) = listener.take() else { unreachable!() };
                return Ok(Some(snapshot));
            }
            Some(Listener::Active { ready, pipe, .. }) => (ready, pipe),
        };
        match ready.try_recv() {
            Ok((value, source)) => {
                *pipe = Some(source);
                Ok(Some(value))
            }
            Err(TryRecvError::Empty) => Ok(None),
            Err(TryRecvError::Disconnected) => Err(match stale {
                Some(line) => gatk(format!("Execution exception retrieving stale future: {line}")),
                None => gatk("ExecutionException attempting to retrieve output from remote process"),
            }),
        }
    }

    pub fn getProcessOutput(&mut self) -> HtsResult<StreamingProcessOutput> {
        let stderr = Self::drainOutputStream(&mut self.stdErrFuture, None)?;
        let stdout = Self::drainOutputStream(&mut self.stdOutFuture, None)?;
        self.processJournal.writeInbound(stdout.as_ref(), stderr.as_ref())?;
        self.startListeners()?;
        // A snapshot is not the child's exit status.
        Ok(ProcessOutput::new(0, stdout, stderr))
    }

    pub fn openAckFIFOForRead(&mut self) -> HtsResult<()> {
        let failure = || gatk("Can't open ack FIFO for read");
        if self.process.is_none() {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        }
        let path = self.ackFIFOFile.as_ref().ok_or_else(failure)?;
        self.ackFIFOInputStream = Some(File::open(path).map_err(|_| failure())?);
        Ok(())
    }

    pub fn waitForAck(&mut self) -> HtsResult<Ack> {
        if self.ackFuture {
            return Err(gatk("An ack request is already outstanding"));
        }
        // Java immediately blocks on Future.get(). Keep the outstanding
        // flag set on read/parse errors, as the failed Future is retained.
        self.ackFuture = true;
        let ack = self.readAck().map_err(|cause| {
            let mut failure = gatk(format!("Exception waiting for ack from Python: {cause}"));
            let mut chain = format!(
                "Caused by: java.util.concurrent.ExecutionException: {cause}\nCaused by: {cause}"
            );
            if let Some(detail) = cause.2 {
                chain.push('\n');
                chain.push_str(&detail);
            }
            failure.2 = Some(chain);
            failure
        })?;
        // The acknowledgment is consumed before the journal is written.
        // A failed write leaves the original future outstanding.
        if self.processJournal.closed() {
            return Err(self.processJournal.writeError());
        }
        if self.processJournal.writer.is_some() {
            self.processJournal.writeLogMessage(&ack.getDisplayMessage())?;
        }
        self.ackFuture = false;
        Ok(ack)
    }

    fn readAck(&mut self) -> HtsResult<Ack> {
        // All three tags are ASCII. A successful ACK needs no heap buffer.
        let mut header = [0; STREAMING_ACK_MESSAGE_SIZE];
        self.readBytes(&mut header, |_| {})?;
        match std::str::from_utf8(&header) {
            Ok(STREAMING_ACK_MESSAGE) => Ok(Ack::new(true)),
            Ok(STREAMING_NCK_MESSAGE) => Ok(Ack::new(false)),
            Ok(STREAMING_NCK_WITH_MESSAGE_MESSAGE) => self.getNckWithMessageResult(),
            _ => {
                let message = "An unrecognized ack string message was written to ack fifo";
                eprintln!("{message}");
                Ok(Ack::withMessage(Some(message.to_owned())))
            }
        }
    }

    fn getNckWithMessageResult(&mut self) -> HtsResult<Ack> {
        let text = self.getBytesFromStream(STREAMING_NCK_WITH_MESSAGE_MESSAGE_LEN_SIZE)?;
        let length = parseInt(&JStr::from(text)).map_err(|e| Failure(3, e.to_string()))?;
        if length < 0 {
            return Err(gatk("Negative ack message length  must be > 0"));
        }
        Ok(Ack::withMessage(Some(self.getBytesFromStream(length as usize)?)))
    }

    fn getBytesFromStream(&mut self, expected: usize) -> HtsResult<String> {
        let mut header = [0u8; STREAMING_NCK_WITH_MESSAGE_MESSAGE_LEN_SIZE];
        let mut message;
        let bytes: &mut [u8] = if expected <= header.len() {
            &mut header[..expected]
        } else {
            message = vec![0; expected];
            &mut message
        };
        let mut text = String::with_capacity(expected);
        // GATK decodes each individual read, including any incomplete UTF-8
        // sequence at its end. Do not decode a concatenation of all chunks.
        self.readBytes(bytes, |chunk| text.push_str(&String::from_utf8_lossy(chunk)))?;
        Ok(text)
    }

    fn readBytes(&mut self, bytes: &mut [u8], mut onRead: impl FnMut(&[u8])) -> HtsResult<()> {
        if bytes.is_empty() {
            return Ok(());
        }
        let input = self.ackFIFOInputStream.as_mut().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"java.io.InputStream.read(byte[], int, int)\" because \"this.ackFIFOInputStream\" is null".into(),
        ))?;
        let expected = bytes.len();
        let mut received = 0;
        while received < expected {
            match input.read(&mut bytes[received..]) {
                Ok(0) => return Err(gatk(format!("Expected message of length {expected} but only found {received} bytes"))),
                Ok(n) => {
                    onRead(&bytes[received..received + n]);
                    received += n;
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(ioFailure("IOException reading from ack fifo", ioReason(&e))),
            }
        }
        Ok(())
    }

    pub fn createDataFIFO(&mut self) -> HtsResult<PathBuf> {
        if self.dataFIFOFile.is_some() {
            return Err(Failure(3, "java.lang.IllegalArgumentException: Only one data FIFO per controller is supported".into()));
        }
        if self.process.is_none() {
            return Err(Failure(3, "java.lang.NullPointerException: Cannot invoke \"java.io.File.getAbsolutePath()\" because \"this.fifoTempDir\" is null".into()));
        }
        let data = self.createFIFOFile(DATA_FIFO_FILE_NAME)?;
        self.dataFIFOFile = Some(data.clone());
        Ok(data)
    }

    fn createFIFOFile(&self, name: &str) -> HtsResult<PathBuf> {
        let root = self.fifoTempDir.as_ref().ok_or_else(|| state("Process has not been started"))?;
        let path = root.directory().join(name);
        if path.exists() {
            fs::remove_file(&path).map_err(|_| Failure(2, format!(
                "org.broadinstitute.hellbender.exceptions.UserException: Could not replace existing file: file://{}", path.display()
            )))?;
        }
        let command = ["mkfifo".to_owned(), path.to_string_lossy().into_owned()];
        let mut settings = ProcessSettings::new(&command);
        settings.getStdoutSettings().setBufferSize(-1);
        settings.setRedirectErrorStream(true);
        let result = ProcessController::new().exec(&settings)?;
        if result.getExitValue() != 0 {
            return Err(gatk(format!(
                "Failure creating FIFO named ({}). Got exit code ({}) stderr ({}) and stdout ({})",
                path.display(), result.getExitValue(), result.getStderr().getBufferString(),
                result.getStdout().getBufferString()
            )));
        }
        if !path.exists() {
            return Err(gatk(format!("FIFO ({}) created but doesn't exist", path.display())));
        }
        if !canWrite(&path) {
            // The caller has not yet recorded the new FIFO for cleanup.
            let _ = fs::remove_file(&path);
            return Err(gatk(format!("FIFO ({}) created isn't writable", path.display())));
        }
        Ok(path)
    }

    pub fn getAsynchronousStreamWriter<T: Send + 'static>(
        &self,
        outputStream: impl Write + Send + 'static,
        itemSerializer: impl Fn(T) -> Vec<u8> + Send + Sync + 'static,
    ) -> AsynchronousStreamWriter<T> {
        AsynchronousStreamWriter::withStream(outputStream, itemSerializer)
    }

    fn closeFIFOs(&mut self) {
        // Keep the one-FIFO-per-controller guard even after the file is gone.
        if self.fifoTempDir.is_none() {
            return;
        }
        for path in [self.dataFIFOFile.as_ref(), self.ackFIFOFile.as_ref()].into_iter().flatten() {
            let _ = fs::remove_file(path);
        }
        self.ackFIFOFile.take();
        self.fifoTempDir.take();
    }

    fn startListeners(&mut self) -> HtsResult<()> {
        let process = self.process.as_mut().ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"java.lang.Process.getInputStream()\" because \"this.process\" is null".into(),
        ))?;
        Listener::start(&mut self.stdOutFuture, &mut process.stdout, &self.settings.stdoutSettings)?;
        if !self.settings.isRedirectErrorStream() {
            Listener::start(&mut self.stdErrFuture, &mut process.stderr, &self.settings.stderrSettings)?;
        }
        Ok(())
    }

    fn tryCleanShutdown(&mut self) {
        if let Some(process) = &mut self.process {
            Listener::cancelPending(&mut self.stdErrFuture, &mut process.stderr);
            Listener::cancelPending(&mut self.stdOutFuture, &mut process.stdout);
            process.child.stdin.take();
        }
    }

    fn waitForExit(&mut self) -> HtsResult<bool> {
        let limit = Instant::now() + Duration::from_secs(REMOTE_PROCESS_TERMINATION_TIMEOUT_SECONDS);
        let child = self.getProcess().ok_or_else(|| state("Process has not been started"))?;
        let mut delay = Duration::from_millis(1);
        loop {
            if child.try_wait().map_err(gatk)?.is_some() { return Ok(true); }
            if Instant::now() >= limit { return Ok(false); }
            thread::sleep(delay.min(limit.saturating_duration_since(Instant::now())));
            delay = (delay * 2).min(Duration::from_millis(50));
        }
    }

    pub fn terminate(&mut self) -> HtsResult<()> {
        if self.process.is_none() {
            return Err(Failure(3, "java.lang.NullPointerException: Cannot invoke \"java.io.File.delete()\" because \"this.fifoTempDir\" is null".into()));
        }
        self.closeFIFOs();
        self.tryCleanShutdown();
        let exited = self.waitForExit()?;
        self.processJournal.close()?;
        if !exited {
            let child = self.getProcess().unwrap();
            #[cfg(unix)]
            {
                unsafe extern "C" { fn kill(pid: i32, sig: i32) -> i32; }
                // SAFETY: this is our unreaped child. Java Process.destroy
                // sends SIGTERM rather than an immediate SIGKILL on Unix.
                unsafe { kill(child.id() as i32, 15); }
            }
            #[cfg(not(unix))]
            let _ = child.kill();
            if !self.waitForExit()? {
                return Err(gatk("Failure terminating remote process"));
            }
        }
        // Removing the FIFO name does not invalidate its open read end.
        // Keep queued acknowledgments readable until the controller drops.
        Ok(())
    }
}

impl Drop for StreamingProcessController<'_> {
    fn drop(&mut self) {
        self.closeFIFOs();
        self.stdErrFuture.take();
        self.stdOutFuture.take();
        if let Some(child) = self.getProcess() {
            child.stdin.take();
        }
    }
}

#[derive(Default)]
struct ProcessJournal {
    name: PathBuf,
    writer: Option<BufWriter<File>>,
}

impl ProcessJournal {
    fn enable(&mut self, command: &str) -> HtsResult<()> {
        use rupicard_jdk::java::util::random::Random;
        let mut random = Random::new(
            std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)
                .unwrap_or_default().as_nanos() as i64 ^ i64::from(std::process::id())
        );
        let file = loop {
            self.name = PathBuf::from(format!("gatkStreamingProcessJournal-{}.txt", random.nextInt()));
            match OpenOptions::new().write(true).create_new(true).open(&self.name) {
                Ok(file) => break file,
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(_) => return Err(gatk(format!(
                    "Error creating streaming process journaling file {command} for command \"{}\"",
                    self.absoluteName().display()
                ))),
            }
        };
        let mut writer = BufWriter::new(file);
        write!(writer, "Initial process command line: {command}\n\n").map_err(|_| gatk(format!(
            "Error creating streaming process journaling file {command} for command \"{}\"",
            self.absoluteName().display()
        )))?;
        self.writer = Some(writer);
        eprintln!("Enabling streaming process journaling file {}", self.name.display());
        Ok(())
    }

    fn absoluteName(&self) -> PathBuf {
        std::path::absolute(&self.name).unwrap_or_else(|_| self.name.clone())
    }

    // A closed Java FileWriter is still non-null. It rejects subsequent
    // writes, whereas a disabled journal never created a file.
    fn closed(&self) -> bool {
        self.writer.is_none() && !self.name.as_os_str().is_empty()
    }

    fn writeOutbound(&mut self, line: &str) -> HtsResult<()> {
        if let Some(writer) = self.writer.as_mut() {
            write!(writer, "Sending: \n[{line}]\n\n").and_then(|_| writer.flush())
                .map_err(|_| gatk("Error writing to output to process journal"))?;
        }
        Ok(())
    }

    fn writeInbound(&mut self, stdout: Option<&Snapshot>, stderr: Option<&Snapshot>) -> HtsResult<()> {
        if self.closed() {
            return Err(self.writeError());
        }
        if let Some(writer) = self.writer.as_mut() {
            let result = (|| -> io::Result<()> {
                for (name, stream) in [("stdout", stdout), ("stderr", stderr)] {
                    if let Some(stream) = stream {
                        writeln!(writer, "Received from {name}: [{}]", stream.getBufferString())?;
                    }
                }
                writeln!(writer)?;
                writer.flush()
            })();
            result.map_err(|_| self.writeError())?;
        }
        Ok(())
    }

    fn writeError(&self) -> Failure {
        gatk(format!("Error writing to journaling file {}", self.absoluteName().display()))
    }

    fn writeStale(&mut self, name: &str, snapshot: &Snapshot) -> HtsResult<()> {
        if self.closed() {
            return Err(self.writeError());
        }
        if let Some(writer) = self.writer.as_mut() {
            writeln!(writer, "Dropping stale {name} output before send: \n{}", snapshot.getBufferString())
                .and_then(|_| writer.flush())
                .map_err(|_| self.writeError())?;
        }
        Ok(())
    }

    fn writeLogMessage(&mut self, message: &str) -> HtsResult<()> {
        if let Some(writer) = self.writer.as_mut() {
            writer.write_all(message.as_bytes()).and_then(|_| writer.flush())
                .map_err(|_| self.writeError())?;
        }
        Ok(())
    }

    fn close(&mut self) -> HtsResult<()> {
        if self.closed() {
            return Err(self.writeError());
        }
        if self.writer.is_some() {
            self.writeLogMessage("Shutting down journal normally")?;
            self.writer.take();
        }
        Ok(())
    }
}
