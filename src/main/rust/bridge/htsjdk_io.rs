//! One JVM per input stream. The pinned HTSJDK decodes each record before it crosses this boundary.
use std::{
    env,
    ffi::OsStr,
    io::{self, BufRead, BufReader, Read, Write},
    path::{Path, PathBuf},
    process::{Child, ChildStdout, Command, Stdio},
    sync::OnceLock,
};

pub(crate) struct JavaStream {
    child: Option<Child>,
    output: BufReader<ChildStdout>,
}

impl BufRead for JavaStream {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let buffer = self.output.fill_buf()?;
        if buffer.is_empty() {
            if let Some(mut child) = self.child.take() {
                let status = child.wait()?;
                if !status.success() {
                    return Err(io::Error::other(format!(
                        "HTSJDK reader exited with {status}"
                    )));
                }
            }
        }
        Ok(buffer)
    }

    fn consume(&mut self, amount: usize) {
        self.output.consume(amount);
    }
}

impl Read for JavaStream {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        let count = self.fill_buf()?.read(out)?;
        self.consume(count);
        Ok(count)
    }
}

impl Drop for JavaStream {
    fn drop(&mut self) {
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

const RELEASE_SHA256: &str = "882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365";

fn verified_release(bridge: &Path) -> Result<&'static PathBuf, String> {
    static RELEASE: OnceLock<Result<PathBuf, String>> = OnceLock::new();
    RELEASE.get_or_init(|| {
        let path = env::var_os("GATK_LOCAL_JAR").or_else(|| env::var_os("GATK_JAR"))
            .map(PathBuf::from).ok_or("Set GATK_LOCAL_JAR to the official GATK 4.7.0.0 local jar")?;
        let java = env::var_os("JAVA").unwrap_or_else(|| "java".into());
        let run = Command::new(java).arg("-cp").arg(bridge)
            .arg("org.biocodecommons.rugatk.io.ReleaseDigest").arg(&path)
            .output().map_err(|e| format!("Cannot verify the GATK local jar: {e}"))?;
        if !run.status.success() {
            return Err(format!("Cannot read release digest: {}", String::from_utf8_lossy(&run.stderr).trim()));
        }
        let actual = std::str::from_utf8(&run.stdout).map_err(|e| e.to_string())?.trim();
        if actual != RELEASE_SHA256 {
            return Err(format!("The HTSJDK compatibility backend requires the official GATK 4.7.0.0 local jar (SHA-256 {RELEASE_SHA256}, found {actual})"));
        }
        Ok(path)
    }).as_ref().map_err(Clone::clone)
}

pub(crate) fn check_io_mode() -> Result<(), String> {
    if let Some(mode) = env::var_os("RUGATK_IO") {
        if mode != "htsjdk" {
            return Err("RUGATK_IO must be htsjdk for the production backend".into());
        }
    }
    Ok(())
}

pub(crate) fn java_command(class: &str) -> Result<Command, String> {
    check_io_mode()?;
    let bridge = env::var_os("RUGATK_BRIDGE_JAR")
        .map(PathBuf::from)
        .or_else(|| env::current_exe().ok().and_then(|exe| exe.parent().map(|dir| dir.join("rugatk-htsjdk.jar"))))
        .filter(|path| path.is_file())
        .ok_or("Build the HTSJDK adapter with scripts/build_htsjdk_bridge.sh and set RUGATK_BRIDGE_JAR")?;
    let classpath = env::join_paths([bridge.as_path(), verified_release(&bridge)?.as_path()])
        .map_err(|e| e.to_string())?;
    let java = env::var_os("JAVA").unwrap_or_else(|| "java".into());
    let mut command = Command::new(java);
    command
        .args([
            "-Dsamjdk.use_async_io_read_samtools=false",
            "-Dsamjdk.use_async_io_write_samtools=true",
            "-Dsamjdk.use_async_io_write_tribble=false",
            "-Dsamjdk.compression_level=2",
            "-cp",
        ])
        .arg(classpath)
        .arg(class);
    Ok(command)
}

pub(crate) fn open_stream(class: &str, args: &[&OsStr]) -> Result<JavaStream, String> {
    pipe_output(java_command(class)?.args(args))
}

pub(crate) fn open_variant_stream(args: &[&OsStr]) -> Result<JavaStream, String> {
    check_io_mode()?;
    let worker = match env::var_os("RUGATK_VARIANT_INPUT_BIN") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe()
            .map_err(|e| format!("Cannot locate the Rust variant reader: {e}"))?
            .with_file_name(format!("gatk-variant-input{}", env::consts::EXE_SUFFIX)),
    };
    pipe_output(Command::new(worker).arg("records").args(args))
}

fn pipe_output(command: &mut Command) -> Result<JavaStream, String> {
    let mut child = command
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|err| format!("Cannot start HTSJDK reader: {err}"))?;
    let stdout = child.stdout.take().expect("piped reader stdout");
    Ok(JavaStream {
        child: Some(child),
        output: BufReader::new(stdout),
    })
}

pub(crate) fn with_stream<T>(
    class: &str,
    args: &[&OsStr],
    read: impl FnOnce(&mut dyn BufRead) -> Result<T, String>,
) -> Result<T, String> {
    read_to_completion(open_stream(class, args)?, read)
}

pub(crate) fn with_reference_reader<T>(
    args: &[&OsStr],
    read: impl FnOnce(&mut dyn BufRead) -> Result<T, String>,
) -> Result<T, String> {
    read_to_completion(pipe_output(reference_reader_command()?.args(args))?, read)
}

pub(crate) fn reference_reader_command() -> Result<Command, String> {
    check_io_mode()?;
    let worker = match env::var_os("RUGATK_REFERENCE_INPUT_BIN") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe()
            .map_err(|e| format!("Cannot locate the Rust FASTA reader: {e}"))?
            .with_file_name(format!("gatk-reference-input{}", env::consts::EXE_SUFFIX)),
    };
    Ok(Command::new(worker))
}

fn read_to_completion<T>(
    mut stream: JavaStream,
    read: impl FnOnce(&mut dyn BufRead) -> Result<T, String>,
) -> Result<T, String> {
    let result = read(&mut stream)?;
    io::copy(&mut stream, &mut io::sink()).map_err(|err| err.to_string())?;
    Ok(result)
}

/// The reference writer process hosts only the pinned HTSJDK and its upstream dependencies.
pub(crate) fn with_reference_writer<T>(
    args: &[&OsStr],
    send: impl FnOnce(&mut dyn Write) -> Result<T, String>,
) -> Result<T, String> {
    let worker = match env::var_os("RUGATK_REFERENCE_OUTPUT_BIN") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe()
            .map_err(|e| format!("Cannot locate the Rust FASTA writer: {e}"))?
            .with_file_name(format!("gatk-reference-output{}", env::consts::EXE_SUFFIX)),
    };
    pipe_input(Command::new(worker).args(args), send)
}

fn pipe_input<T>(
    command: &mut Command,
    send: impl FnOnce(&mut dyn Write) -> Result<T, String>,
) -> Result<T, String> {
    let mut child = command
        .stdin(Stdio::piped())
        .spawn()
        .map_err(|e| format!("Cannot start HTSJDK writer: {e}"))?;
    let mut input = child.stdin.take().expect("piped writer stdin");
    let result = send(&mut input);
    drop(input);
    if result.is_err() {
        let _ = child.kill();
    }
    let status = child.wait().map_err(|e| e.to_string())?;
    let value = result?;
    if !status.success() {
        return Err(format!("HTSJDK writer exited with {status}"));
    }
    Ok(value)
}
