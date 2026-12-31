// Build the audited in-memory subset only on the pinned BWA platform.
use sha2::{Digest, Sha256};
use std::{env, path::PathBuf, process::Command};

pub fn build() {
    if env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("linux")
        || env::var("CARGO_CFG_TARGET_ARCH").as_deref() != Ok("x86_64")
    {
        return;
    }
    let src = PathBuf::from("integrations/fermilite");
    let dir = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let archive = dir.join("librugatk_fml.a");
    for var in ["CC", "AR"] {
        println!("cargo:rerun-if-env-changed={var}");
    }
    println!("cargo:rerun-if-changed={}", src.display());
    let manifest = std::fs::read_to_string(src.join("sources.sha256")).unwrap();
    let mut objects = Vec::new();
    for line in manifest.lines() {
        let (sum, name) = line.split_once("  ").unwrap();
        let file = src.join(name);
        assert_eq!(
            format!("{:x}", Sha256::digest(std::fs::read(&file).unwrap())),
            sum,
            "unexpected FermiLite source {name}"
        );
        if file.extension().is_none_or(|ext| ext != "c") {
            continue;
        }
        let obj = dir.join(file.file_name().unwrap()).with_extension("o");
        let status = Command::new(env::var_os("CC").unwrap_or_else(|| "cc".into()))
            .args([
                "-std=gnu11",
                "-O2",
                "-fPIC",
                "-fvisibility=hidden",
                "-fcommon",
                "-fno-strict-aliasing",
                "-c",
            ])
            .arg(&file)
            .arg("-o")
            .arg(&obj)
            .status()
            .unwrap();
        assert!(status.success(), "compiling {name}");
        objects.push(obj);
    }
    assert_eq!(objects.len(), 14);
    if archive.exists() {
        std::fs::remove_file(&archive).unwrap();
    }
    assert!(
        Command::new(env::var_os("AR").unwrap_or_else(|| "ar".into()))
            .arg("crs")
            .arg(&archive)
            .args(objects)
            .status()
            .unwrap()
            .success()
    );
    println!("cargo:rustc-link-search=native={}", dir.display());
    for lib in ["static=rugatk_fml", "m", "pthread"] {
        println!("cargo:rustc-link-lib={lib}");
    }
}
