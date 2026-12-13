use std::{env, path::PathBuf, process::Command};

fn main() {
    const SOURCE: &str = "src/main/java/org/biocodecommons/rugatk/bridge/NativeIndexCodec.java";
    println!("cargo:rerun-if-changed={SOURCE}");
    println!("cargo:rerun-if-env-changed=JAVA_HOME");
    if env::var_os("CARGO_FEATURE_HTSJDK_JNI").is_none() {
        return;
    }
    let compiler = env::var_os("JAVA_HOME")
        .map(|home| {
            PathBuf::from(home)
                .join("bin")
                .join(format!("javac{}", env::consts::EXE_SUFFIX))
        })
        .unwrap_or_else(|| PathBuf::from("javac"));
    let status = Command::new(compiler)
        .args(["-proc:none", "--release", "17", "-d"])
        .arg(env::var_os("OUT_DIR").expect("Cargo sets OUT_DIR"))
        .arg(SOURCE)
        .status()
        .expect("A JDK 17 compiler is required to build the HTSJDK callback");
    assert!(status.success(), "could not compile the HTSJDK callback");
}
