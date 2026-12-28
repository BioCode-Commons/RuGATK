//! One JVM per input stream. The pinned HTSJDK decodes each record before it crosses this boundary.
use std::{
    env,
    ffi::OsStr,
    io::{self, BufRead, BufReader, Read, Write},
    path::PathBuf,
    process::{Child, ChildStdout, Command, Stdio},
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

pub(crate) fn check_io_mode() -> Result<(), String> {
    if cfg!(feature = "jvm-free") {
        return Err("HTSJDK Java helpers are disabled in the JVM-free build".into());
    }
    if let Some(mode) = env::var_os("RUGATK_IO") {
        if mode != "htsjdk" {
            return Err("RUGATK_IO must be htsjdk for the production backend".into());
        }
    }
    Ok(())
}

pub(crate) fn variant_command() -> Result<Command, String> {
    check_io_mode()?;
    let worker = match env::var_os("RUGATK_VARIANT_INPUT_BIN") {
        Some(path) => PathBuf::from(path),
        None => env::current_exe()
            .map_err(|e| format!("Cannot locate the Rust variant reader: {e}"))?
            .with_file_name(format!("gatk-variant-input{}", env::consts::EXE_SUFFIX)),
    };
    Ok(Command::new(worker))
}

pub(crate) fn open_variant_stream(args: &[&OsStr]) -> Result<JavaStream, String> {
    pipe_output(variant_command()?.arg("records").args(args))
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
    if cfg!(feature = "jvm-free") {
        check_io_mode()?;
    }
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

#[cfg(not(any(feature = "htsjdk-jni", feature = "jvm-free")))]
pub(crate) fn external_read_status(
    tool: &str,
    args: &[String],
) -> Result<std::process::ExitStatus, String> {
    check_io_mode()?;
    let exe = env::current_exe()
        .map_err(|e| e.to_string())?
        .with_file_name("gatk-read-input");
    Command::new(exe)
        .arg(tool)
        .args(args)
        .status()
        .map_err(|e| e.to_string())
}
#[cfg(not(any(feature = "htsjdk-jni", feature = "jvm-free")))]
pub(crate) fn external_read_tool(tool: &str, args: &[String]) -> Result<(), String> {
    let status = external_read_status(tool, args)?;
    if status.success() {
        Ok(())
    } else {
        Err(format!("{tool} exited with {status}"))
    }
}
