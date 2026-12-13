//! Reuse one Java arithmetic session per calling thread.
use std::{
    cell::RefCell,
    fmt::Write as _,
    io::{self, BufRead, BufReader, Write},
    process::{Child, ChildStdin, ChildStdout, Stdio},
};

struct Session {
    child: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
}

impl Session {
    fn start() -> Result<Self, String> {
        let mut child =
            crate::htsjdk_io::java_command("org.biocodecommons.rugatk.io.GenotypeMath")?
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .spawn()
                .map_err(|e| format!("Cannot start genotype math adapter: {e}"))?;
        let input = child.stdin.take().expect("piped Java stdin");
        let output = BufReader::new(child.stdout.take().expect("piped Java stdout"));
        Ok(Self {
            child,
            input,
            output,
        })
    }

    fn evaluate(&mut self, request: &str) -> io::Result<Result<i64, String>> {
        self.input.write_all(request.as_bytes())?;
        self.input.flush()?;
        let mut reply = String::new();
        self.output.read_line(&mut reply)?;
        if !reply.ends_with('\n') {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "incomplete genotype math response",
            ));
        }
        let line = reply.trim_end_matches(['\r', '\n']);
        if let Some(message) = line.strip_prefix("ERR ") {
            return Ok(Err(message.to_owned()));
        }
        let result = line
            .strip_prefix("OK ")
            .and_then(|s| s.parse::<i64>().ok())
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid genotype math response")
            })?;
        Ok(Ok(result))
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

thread_local! {
    static SESSION: RefCell<Option<Session>> = const { RefCell::new(None) };
}

pub(crate) fn evaluate(command: &str, args: impl IntoIterator<Item = u32>) -> Result<i64, String> {
    let mut request = command.to_owned();
    for value in args {
        let value = i32::try_from(value).map_err(|_| "argument exceeds the Java int range")?;
        write!(request, " {value}").expect("writing to String");
    }
    request.push('\n');
    SESSION.with_borrow_mut(|slot| {
        if slot.is_none() {
            *slot = Some(Session::start()?);
        }
        match slot
            .as_mut()
            .expect("initialized session")
            .evaluate(&request)
        {
            Ok(response) => response,
            Err(error) => {
                // A truncated or malformed reply makes this stream unusable for later calls.
                *slot = None;
                Err(format!(
                    "Genotype math adapter communication failed: {error}"
                ))
            }
        }
    })
}

pub(crate) fn evaluate_int(
    command: &str,
    args: impl IntoIterator<Item = u32>,
) -> Result<i32, String> {
    i32::try_from(evaluate(command, args)?)
        .map_err(|_| "genotype math response exceeds Java int range".into())
}
