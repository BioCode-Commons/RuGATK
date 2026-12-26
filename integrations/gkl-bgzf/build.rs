//! Build the C ABI shim only. Do not link GKL's zlib symbols into unrelated tools.
use std::{env, path::PathBuf, process::Command};
pub(super) fn build() {
    assert_eq!(env::var("TARGET").unwrap(), "x86_64-unknown-linux-gnu");
    println!("cargo:rerun-if-env-changed=GKL_DIR");
    let dir = PathBuf::from(env::var_os("GKL_DIR").expect("GKL_DIR"))
        .canonicalize()
        .unwrap();
    for (file, hash) in [
        (
            "igzip_lib.h",
            "a530a15b04b0745d406289d3448b0e7ee8313ab00d6582711a7285368be20af5",
        ),
        (
            "libgkl_compression.so",
            "aa6e24bba8f3ee197c2c889d3eb6386e88938e045094ce8b24a7f6605c199a48",
        ),
        #[cfg(feature = "htsjdk-libdeflate")]
        (
            "libjlibdeflate.so",
            "3d23f7857031f32b592e4b49bb1435e39f81d9f4f937ab83f015f0c546712deb",
        ),
    ] {
        let p = dir.join(file);
        println!("cargo:rerun-if-changed={}", p.display());
        let digest = Command::new("sha256sum").arg(&p).output().unwrap();
        assert!(digest.status.success());
        assert_eq!(
            String::from_utf8_lossy(&digest.stdout)
                .split_whitespace()
                .next(),
            Some(hash)
        );
    }
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let obj = out.join("gkl_adapter.o");
    let source = "integrations/gkl-bgzf/adapter.c";
    println!("cargo:rerun-if-changed={source}");
    assert!(Command::new("cc")
        .args(["-c", "-O2", "-fPIC", "-Wall", "-Werror", "-I"])
        .arg(&dir)
        .arg(source)
        .arg("-o")
        .arg(&obj)
        .status()
        .unwrap()
        .success());
    assert!(Command::new("ar")
        .arg("rcs")
        .arg(out.join("libgkl_adapter.a"))
        .arg(&obj)
        .status()
        .unwrap()
        .success());
    println!(
        "cargo:rustc-env=RUGATK_GKL_LIB={}",
        dir.join("libgkl_compression.so").display()
    );
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=gkl_adapter");
    println!("cargo:rustc-link-lib=dl");
}
