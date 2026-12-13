use std::{
    env,
    ffi::OsString,
    fs,
    path::{Path, PathBuf},
    process::Command,
};

fn run(
    mut command: Command,
    tool: &str,
    inputs: &[PathBuf],
    reference: Option<&Path>,
    flags: &[&str],
    output: &Path,
) -> (Vec<u8>, Vec<u8>) {
    command.arg(tool);
    for input in inputs {
        command.arg("-I").arg(input);
    }
    if let Some(reference) = reference {
        command.arg("-R").arg(reference);
    }
    let result = command.args(flags).arg("-O").arg(output).output().unwrap();
    assert!(
        result.status.success(),
        "{command:?}\n{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let contents = fs::read(output).unwrap();
    fs::remove_file(output).unwrap();
    (result.stdout, contents)
}

pub fn compare(tool: &str) {
    let dir = PathBuf::from(env::var_os("RUGATK_READ_TEST_DIR").expect("set RUGATK_READ_TEST_DIR"));
    let reference = dir.join("reference.fasta");
    let java = env::var_os("JAVA").unwrap_or_else(|| OsString::from("java"));
    let jar = env::var_os("GATK_JAR").expect("set GATK_JAR to the GATK 4.7.0.0 local jar");
    let output = env::temp_dir().join(format!("rugatk-{tool}-{}.out", std::process::id()));
    let cases: &[&[&str]] = &[
        &["NA12878.sam"],
        &["NA12878.bam"],
        &["NA12878.cram"],
        &["NA12878.v21.cram"],
        &["NA12878.sam", "NA12878.bam"],
    ];
    for files in cases {
        if tool == "GetSampleName" && files.len() != 1 {
            continue;
        }
        let inputs: Vec<_> = files.iter().map(|f| dir.join(f)).collect();
        let reference = files
            .iter()
            .any(|f| f.ends_with(".cram"))
            .then_some(reference.as_path());
        let optional_flags: &[&str] = if tool == "GetSampleName" {
            &["--use-url-encoding"]
        } else {
            &["--disable-tool-default-read-filters"]
        };
        for flags in [&[][..], optional_flags] {
            let mut upstream = Command::new(&java);
            upstream.arg("-jar").arg(&jar);
            let expected = run(upstream, tool, &inputs, reference, flags, &output);
            let actual = run(
                Command::new(env!("CARGO_BIN_EXE_gatk-rs")),
                tool,
                &inputs,
                reference,
                flags,
                &output,
            );
            assert_eq!(actual, expected, "{tool} {files:?} {flags:?}");
        }
    }
}
