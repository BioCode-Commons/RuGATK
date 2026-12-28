//! Verify the native codecs. Their symbols are loaded privately at run time.
use std::{env, path::PathBuf, process::Command};
pub(super) fn build() {
    assert_eq!(env::var("TARGET").unwrap(), "x86_64-unknown-linux-gnu");
    println!("cargo:rerun-if-env-changed=GKL_DIR");
    let dir = PathBuf::from(env::var_os("GKL_DIR").expect("GKL_DIR"))
        .canonicalize()
        .unwrap();
    for (file, hash) in [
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
    println!(
        "cargo:rustc-env=RUGATK_GKL_LIB={}",
        dir.join("libgkl_compression.so").display()
    );
}
