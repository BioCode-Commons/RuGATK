use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};

pub fn reference() -> PathBuf {
    env::var_os("RUGATK_FASTA_REFERENCE")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            PathBuf::from(
                env::var_os("RUGATK_READ_TEST_DIR")
                    .expect("provide RUGATK_FASTA_REFERENCE or RUGATK_READ_TEST_DIR"),
            )
            .join("reference.fasta")
        })
}

pub fn java() -> Command {
    let mut cmd = Command::new(env::var_os("JAVA").unwrap_or_else(|| "java".into()));
    cmd.arg("-jar")
        .arg(env::var_os("GATK_JAR").expect("provide the official GATK 4.7.0.0 jar"));
    cmd
}

pub fn compare(dir: &Path, tool: &str, args: &[&str], label: &str) {
    let reference = reference();
    let mut results = Vec::new();
    for (engine, mut cmd) in [
        ("java", java()),
        ("rust", Command::new(env!("CARGO_BIN_EXE_gatk-rs"))),
    ] {
        let path = dir.join(format!("{label}-{engine}.fa"));
        let result = cmd
            .arg(tool)
            .arg("-R")
            .arg(&reference)
            .args(args)
            .arg("-O")
            .arg(&path)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{engine} {tool} {label}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        results.push([
            result.stdout,
            fs::read(&path).unwrap(),
            fs::read(path.with_extension("fa.fai")).unwrap(),
            fs::read(path.with_extension("dict")).unwrap(),
        ]);
    }
    for (i, artifact) in ["stdout", "FASTA", "FASTA index", "sequence dictionary"]
        .iter()
        .enumerate()
    {
        assert!(
            results[0][i] == results[1][i],
            "{tool} {label}: {artifact} differs, see {}",
            dir.display()
        );
    }
}

pub fn temp_dir(name: &str) -> PathBuf {
    let dir = env::temp_dir().join(format!("rugatk-fasta-{name}-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir
}
