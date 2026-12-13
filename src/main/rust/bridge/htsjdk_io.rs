//! One JVM per input stream. The pinned HTSJDK decodes each record before it crosses this boundary.
use sha2::{Digest, Sha256};
use std::{
    env,
    ffi::OsStr,
    fs::File,
    io::{self, BufRead, BufReader, Read},
    path::PathBuf,
    process::{Child, ChildStdout, Command, Stdio},
    sync::OnceLock,
};

pub(crate) fn use_htsjdk() -> Result<bool, String> {
    match env::var("RUGATK_IO").as_deref() {
        Ok("htsjdk") | Err(env::VarError::NotPresent) => Ok(true),
        Ok("alternative") => Ok(false),
        _ => Err("RUGATK_IO must be htsjdk or alternative".into()),
    }
}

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

fn verified_release() -> Result<&'static PathBuf, String> {
    static RELEASE: OnceLock<Result<PathBuf, String>> = OnceLock::new();
    RELEASE.get_or_init(|| {
        let path = env::var_os("GATK_LOCAL_JAR").or_else(|| env::var_os("GATK_JAR"))
            .map(PathBuf::from).ok_or("Set GATK_LOCAL_JAR to the official GATK 4.7.0.0 local jar")?;
        let mut file = File::open(&path).map_err(|error| format!("{}: {error}", path.display()))?;
        let mut digest = Sha256::new();
        io::copy(&mut file, &mut digest).map_err(|error| error.to_string())?;
        let actual = format!("{:x}", digest.finalize());
        if actual != RELEASE_SHA256 {
            return Err(format!("The HTSJDK compatibility backend requires the official GATK 4.7.0.0 local jar (SHA-256 {RELEASE_SHA256}, found {actual})"));
        }
        Ok(path)
    }).as_ref().map_err(Clone::clone)
}

pub(crate) fn open_stream(class: &str, args: &[&OsStr]) -> Result<JavaStream, String> {
    let bridge = env::var_os("RUGATK_BRIDGE_JAR")
        .map(PathBuf::from)
        .or_else(|| env::current_exe().ok().and_then(|exe| exe.parent().map(|dir| dir.join("rugatk-htsjdk.jar"))))
        .filter(|path| path.is_file())
        .ok_or("Build the HTSJDK adapter with scripts/build_htsjdk_bridge.sh and set RUGATK_BRIDGE_JAR")?;
    let classpath = env::join_paths([bridge.as_path(), verified_release()?.as_path()])
        .map_err(|e| e.to_string())?;
    let java = env::var_os("JAVA").unwrap_or_else(|| "java".into());
    let mut child = Command::new(java)
        .args([
            "-Dsamjdk.use_async_io_read_samtools=false",
            "-Dsamjdk.use_async_io_write_samtools=true",
            "-Dsamjdk.use_async_io_write_tribble=false",
            "-Dsamjdk.compression_level=2",
            "-cp",
        ])
        .arg(classpath)
        .arg(class)
        .args(args)
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|err| format!("Cannot start HTSJDK reader: {err}"))?;
    let stdout = child.stdout.take().expect("piped Java stdout");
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
    let mut stream = open_stream(class, args)?;
    let result = read(&mut stream)?;
    io::copy(&mut stream, &mut io::sink()).map_err(|err| err.to_string())?;
    Ok(result)
}
