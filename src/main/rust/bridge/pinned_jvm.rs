//! Verify the embedded Maven artifact lock before constructing a JVM classpath.
use std::{
    env,
    io::Write,
    path::Path,
    process::{Command, Stdio},
};

pub(crate) const READ_COMMAND: &str = concat!(
    include_str!("reference-release.sha256"),
    include_str!("read-release.sha256"),
    include_str!("header-release.sha256"),
    include_str!("cloud-release.sha256")
);

pub(crate) const GET_PILEUP_SUMMARIES_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("opencsv-reader-release.sha256"),
    include_str!("opencsv-release.sha256"),
    include_str!("get-pileup-summaries-usage.sha256")
);
pub(crate) const CALCULATE_CONTAMINATION_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("opencsv-reader-release.sha256"),
    include_str!("opencsv-release.sha256"),
    include_str!("calculate-contamination-usage.sha256")
);
pub(crate) const GET_NORMAL_ARTIFACT_DATA_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("opencsv-reader-release.sha256"),
    include_str!("opencsv-release.sha256"),
    include_str!("get-normal-artifact-data-usage.sha256")
);
pub(crate) const REBLOCK_GVCF_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("genomicsdb-release.sha256"),
    include_str!("reblock-gvcf-usage.sha256")
);

pub(crate) const LEARN_READ_ORIENTATION_MODEL_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("opencsv-reader-release.sha256"),
    include_str!("opencsv-release.sha256"),
    include_str!("learn-read-orientation-model-usage.sha256")
);

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
pub(crate) const ADD_FLOW_SNV_QUALITY_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("add-flow-snv-quality-usage.sha256")
);

#[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
pub(crate) const FLOW_PAIR_HMM_ALIGN_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("flow-pair-hmm-align-usage.sha256")
);

pub(crate) const HAPLOTYPE_CALLER_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("commons-collections-list.sha256"),
    include_str!("fastutil-release.sha256"),
    include_str!("jgrapht.sha256"),
    include_str!("smithwaterman-release.sha256"),
    include_str!("pairhmm-release.sha256"),
    include_str!("guava-release.sha256"),
    include_str!("haplotype-caller-usage.sha256")
);

pub(crate) const GENOTYPE_GVCFS_COMMAND: &str = concat!(
    include_str!("picard-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("genomicsdb-release.sha256"),
    include_str!("genotype-gvcfs-usage.sha256")
);

pub(crate) const GENOMICS_DB_IMPORT_COMMAND: &str = concat!(
    include_str!("reference-release.sha256"),
    include_str!("read-release.sha256"),
    include_str!("header-release.sha256"),
    include_str!("feature-release.sha256"),
    include_str!("cloud-release.sha256"),
    include_str!("genomicsdb-release.sha256"),
    include_str!("genomicsdb-usage.sha256")
);

pub(crate) fn verified_classpath(dir: &Path, manifest: &str) -> Result<String, String> {
    let dir = dir
        .canonicalize()
        .map_err(|e| format!("Java dependency directory: {e}"))?;
    // Hash every archive on every launch, including the original GenomicsDB
    // libraries. A missing accelerator or a digest mismatch takes the same
    // checksum-command path as the other read and variant workers.
    let variant_cloud = manifest.contains("  rugatk-variant-usage.jar\n")
        && manifest.contains("  rugatk-cloud-dependencies.jar\n");
    #[cfg(all(feature = "htsjdk-jni", feature = "jdk-math"))]
    let flow_command = manifest == FLOW_PAIR_HMM_ALIGN_COMMAND || manifest == ADD_FLOW_SNV_QUALITY_COMMAND;
    #[cfg(not(all(feature = "htsjdk-jni", feature = "jdk-math")))]
    let flow_command = false;
    let use_hashlib = variant_cloud || flow_command
        || manifest == READ_COMMAND
        || manifest == GET_PILEUP_SUMMARIES_COMMAND
        || manifest == CALCULATE_CONTAMINATION_COMMAND
        || manifest == GET_NORMAL_ARTIFACT_DATA_COMMAND
        || manifest == REBLOCK_GVCF_COMMAND
        || manifest == HAPLOTYPE_CALLER_COMMAND
        || manifest == LEARN_READ_ORIENTATION_MODEL_COMMAND
        || manifest == GENOTYPE_GVCFS_COMMAND
        || manifest == GENOMICS_DB_IMPORT_COMMAND;
    if !use_hashlib || !verified_by_hashlib(&dir, manifest) {
        verify_with_checksum_command(&dir, manifest)?;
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

// The original Python launch environment already supplies hashlib. Compare the
// individual digests in Rust. A missing accelerator or any disagreement goes
// through the normal checksum command and its existing diagnostics.
fn verified_by_hashlib(dir: &Path, manifest: &str) -> bool {
    const DIGEST: &str = r#"import hashlib, sys
for name in sys.argv[1:]:
    digest = hashlib.sha256()
    with open(name, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    print(digest.hexdigest())
"#;
    let mut command = Command::new("python3");
    command.args(["-I", "-S", "-c", DIGEST]).current_dir(dir);
    let mut expected = String::new();
    for line in manifest.lines() {
        let (digest, name) = line.split_once("  ").expect("embedded digest and filename");
        command.arg(name);
        expected.push_str(digest);
        expected.push('\n');
    }
    command.output().is_ok_and(|result| {
        result.status.success() && result.stdout == expected.as_bytes()
    })
}

fn verify_with_checksum_command(dir: &Path, manifest: &str) -> Result<(), String> {
    let mut child = match Command::new("sha256sum")
        .args(["-c", "-"])
        .current_dir(dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
    {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Command::new("shasum")
            .args(["-a", "256", "-c", "-"])
            .current_dir(dir)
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
    Ok(())
}

/// Pass the packaged launcher's user JVM options after the tool defaults.
pub(crate) fn launcher_options<'a>(
    mut builder: jni::InitArgsBuilder<'a>,
) -> Result<jni::InitArgsBuilder<'a>, String> {
    let Some(raw) = std::env::var_os("RUGATK_LAUNCHER_JVM_OPTIONS") else {
        return Ok(builder);
    };
    // java -jar consumes command-line module options and selects the classpath
    // from the final -jar option. The JNI invocation API takes joined values.
    #[cfg(unix)]
    let bytes = {
        use std::os::unix::ffi::OsStringExt;
        raw.into_vec()
    };
    #[cfg(not(unix))]
    let bytes = raw
        .into_string()
        .map_err(|_| "Unrepresentable launcher JVM option")?
        .into_bytes();
    let mut tokens = bytes.split(|b| *b == b'\n').filter(|s| !s.is_empty());
    while let Some(token) = tokens.next() {
        if matches!(token, b"-cp" | b"-classpath" | b"--class-path") {
            tokens
                .next()
                .ok_or("Java classpath option requires a value")?;
            continue;
        }
        if token.starts_with(b"--class-path=") {
            continue;
        }
        let mut value = token.to_vec();
        if matches!(
            token,
            b"--add-opens"
                | b"--add-exports"
                | b"--add-reads"
                | b"--add-modules"
                | b"--limit-modules"
                | b"--module-path"
                | b"-p"
                | b"--upgrade-module-path"
                | b"--patch-module"
                | b"--enable-native-access"
        ) {
            if token == b"-p" {
                value = b"--module-path".to_vec();
            }
            value.push(b'=');
            value.extend_from_slice(tokens.next().ok_or("Java module option requires a value")?);
        }
        #[cfg(unix)]
        {
            builder =
                builder.option_encoded(std::ffi::CString::new(value).map_err(|e| e.to_string())?);
        }
        #[cfg(not(unix))]
        {
            builder = builder.option(String::from_utf8(value).map_err(|e| e.to_string())?);
        }
    }
    Ok(builder)
}
