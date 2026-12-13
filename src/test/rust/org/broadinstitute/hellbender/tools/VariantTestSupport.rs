use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
};

pub fn phase3() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("src/test/resources/org/broadinstitute/hellbender/tools/walkers/variantutils/VariantsToTable/VCFWithGenotypes_1000G.phase3.snippet.vcf")
}

pub fn invoke(mut cmd: Command, tool: &str, input: &Path, flags: &str, output: &Path) -> Vec<u8> {
    let res = cmd
        .arg(tool)
        .arg("-V")
        .arg(input)
        .args(flags.split_whitespace())
        .arg("-O")
        .arg(output)
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "{tool} {flags}: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    res.stdout
}

pub fn compare(tool: &str, input: &Path, flags: &str, label: &str) {
    let jar =
        env::var_os("GATK_JAR").expect("provide the pinned GATK 4.7.0.0 local jar in GATK_JAR");
    let mut java = Command::new(env::var_os("JAVA").unwrap_or_else(|| "java".into()));
    java.arg("-jar").arg(jar);
    let rust = Command::new(env!("CARGO_BIN_EXE_gatk-rs"));
    let prefix = env::temp_dir().join(format!("rugatk-{label}-{}", std::process::id()));
    let upstream = prefix.with_extension("java");
    let native = prefix.with_extension("rust");
    let expected_stdout = invoke(java, tool, input, flags, &upstream);
    let stdout = invoke(rust, tool, input, flags, &native);
    assert_eq!(expected_stdout, stdout, "{tool} {label} stdout differs");
    let want = fs::read(&upstream).unwrap();
    let got = fs::read(&native).unwrap();
    assert!(
        want == got,
        "{tool} {label} output differs ({} Java bytes, {} Rust bytes), see {} and {}",
        want.len(),
        got.len(),
        upstream.display(),
        native.display()
    );
    fs::remove_file(upstream).unwrap();
    fs::remove_file(native).unwrap();
}
