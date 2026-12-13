//! Verify the embedded Maven artifact lock before constructing a JVM classpath.
use std::{
    env,
    io::Write,
    path::Path,
    process::{Command, Stdio},
};

pub(crate) fn verified_classpath(dir: &Path, manifest: &str) -> Result<String, String> {
    let dir = dir
        .canonicalize()
        .map_err(|e| format!("Java dependency directory: {e}"))?;
    let mut child = match Command::new("sha256sum")
        .args(["-c", "-"])
        .current_dir(&dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
    {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Command::new("shasum")
            .args(["-a", "256", "-c", "-"])
            .current_dir(&dir)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn(),
        other => other,
    }
    .map_err(|e| format!("Could not verify Java dependency JARs: {e}"))?;
    child
        .stdin
        .take()
        .expect("piped checksum manifest")
        .write_all(manifest.as_bytes())
        .map_err(|e| e.to_string())?;
    let check = child.wait_with_output().map_err(|e| e.to_string())?;
    if !check.status.success() {
        return Err(format!(
            "Java dependency checksum failure: {}{}",
            String::from_utf8_lossy(&check.stdout),
            String::from_utf8_lossy(&check.stderr)
        ));
    }
    let paths = manifest.lines().map(|line| {
        dir.join(
            line.split_once("  ")
                .expect("embedded digest and filename")
                .1,
        )
    });
    env::join_paths(paths)
        .map_err(|e| e.to_string())?
        .into_string()
        .map_err(|_| "Java classpath is not Unicode".into())
}
