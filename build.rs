#[path = "integrations/jvm-abi/class.rs"]
mod class;
#[path = "src/main/rust/org/broadinstitute/hellbender/utils/read/ReadConstants.rs"]
mod read_constants;
#[path = "integrations/jvm-abi/reference.rs"]
mod reference;
use std::{env, path::PathBuf, process::Command};

fn main() {
    const SOURCE: &str = "src/main/java/org/biocodecommons/rugatk/bridge/NativeIndexCodec.java";
    println!("cargo:rerun-if-changed={SOURCE}");
    println!("cargo:rerun-if-env-changed=JAVA_HOME");
    if env::var_os("CARGO_FEATURE_HTSJDK_JNI").is_none() {
        return;
    }
    reference::write(&PathBuf::from(
        env::var_os("OUT_DIR").expect("Cargo sets OUT_DIR"),
    ))
    .expect("compile reference argument JNI signatures");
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
