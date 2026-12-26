//! Reuse one external-library JVM in a Rust helper process per calling thread.
#[cfg(not(feature = "jvm-free"))]
use std::{
    cell::RefCell,
    env,
    fmt::Write as _,
    io::{self, BufRead, BufReader, Write},
    path::PathBuf,
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
};

#[cfg(not(feature = "jvm-free"))]
struct Session {
    child: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
}

#[cfg(not(feature = "jvm-free"))]
impl Session {
    fn start() -> Result<Self, String> {
        let worker = match env::var_os("RUGATK_GENOTYPE_MATH_BIN") {
            Some(path) => PathBuf::from(path),
            None => env::current_exe()
                .map_err(|e| format!("Cannot locate genotype math helper: {e}"))?
                .with_file_name(format!("gatk-genotype-math{}", env::consts::EXE_SUFFIX)),
        };
        let mut child = Command::new(&worker)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| {
                format!(
                    "Cannot start genotype math helper {}: {e}",
                    worker.display()
                )
            })?;
        let input = child.stdin.take().expect("piped helper stdin");
        let output = BufReader::new(child.stdout.take().expect("piped helper stdout"));
        let mut session = Self {
            child,
            input,
            output,
        };
        let mut reply = String::new();
        session
            .output
            .read_line(&mut reply)
            .map_err(|e| e.to_string())?;
        if reply.trim_end_matches(['\r', '\n']) == "READY" {
            Ok(session)
        } else {
            Err(format!(
                "Cannot initialize genotype math helper: {}",
                reply
                    .trim_end()
                    .strip_prefix("ERR ")
                    .unwrap_or("missing startup response")
            ))
        }
    }

    fn evaluate(&mut self, request: &str) -> io::Result<Result<String, String>> {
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
        let result = line.strip_prefix("OK ").map(str::to_owned).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid genotype math response")
        })?;
        Ok(Ok(result))
    }
}

#[cfg(not(feature = "jvm-free"))]
impl Drop for Session {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

#[cfg(not(feature = "jvm-free"))]
thread_local! {
    static SESSION: RefCell<Option<Session>> = const { RefCell::new(None) };
}

#[cfg(feature = "jvm-free")]
fn evaluate(command: &str, _: impl IntoIterator<Item = i32>) -> Result<String, String> {
    Err(format!("Genotype math operation {command} is not available in the JVM-free build"))
}

#[cfg(not(feature = "jvm-free"))]
fn evaluate(command: &str, args: impl IntoIterator<Item = i32>) -> Result<String, String> {
    let mut request = command.to_owned();
    for value in args {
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

pub(crate) fn java_int(value: u32) -> Result<i32, String> {
    i32::try_from(value).map_err(|_| "argument exceeds the Java int range".into())
}

fn integer(command: &str, args: impl IntoIterator<Item = i32>) -> Result<i64, String> {
    evaluate(command, args)?
        .parse()
        .map_err(|_| "invalid integer from genotype math adapter".into())
}

pub(crate) fn binomial(n: i32, k: i32) -> Result<i64, String> {
    #[cfg(feature = "jvm-free")]
    return commons_math::combinatorics::binomial_coefficient(n, k)
        .map_err(|e| format!("binomialCoefficient({n}, {k}): {e:?}"));
    #[cfg(not(feature = "jvm-free"))]
    integer("binomial", [n, k])
}

pub(crate) fn approximate_binomial_diagnostic(
    n: i32,
    k: i32,
    ploidy: i32,
    allele_count: i32,
) -> Result<String, String> {
    evaluate("approx", [n, k, ploidy, allele_count])
}

pub(crate) fn factorial_log(n: u32) -> Result<f64, String> {
    integer("factorialLog", [java_int(n)?]).map(|bits| f64::from_bits(bits as u64))
}

pub(crate) fn log10_e() -> Result<f64, String> {
    integer("log10E", []).map(|bits| f64::from_bits(bits as u64))
}

/// Carry a double argument without rounding through the numeric worker's integer protocol.
pub(crate) fn unary_double(name: &str, value: f64) -> Result<f64, String> {
    let bits = value.to_bits();
    integer(name, [(bits >> 32) as i32, bits as i32]).map(|bits| f64::from_bits(bits as u64))
}

pub(crate) fn binomial_log(n: i32, k: i32) -> Result<f64, String> {
    integer("binomialLog", [n, k]).map(|bits| f64::from_bits(bits as u64))
}

pub(crate) fn format_range(from: i32, to: i32) -> Result<String, String> {
    evaluate("formatRange", [from, to])
}
