//! Verify the GKL library before recording its path in the executable.
use sha2::{Digest, Sha256};
use std::{env, fs::File, io, path::PathBuf};

pub(super) fn build() {
    assert_eq!(env::var("TARGET").unwrap(), "x86_64-unknown-linux-gnu");
    println!("cargo:rerun-if-env-changed=GKL_DIR");
    let dir = PathBuf::from(env::var_os("GKL_DIR").expect("GKL_DIR"))
        .canonicalize()
        .unwrap();
    let path = dir.join("libgkl_compression.so");
    println!("cargo:rerun-if-changed={}", path.display());
    let mut library = File::open(&path)
        .unwrap_or_else(|error| panic!("Cannot open {}: {error}", path.display()));
    let mut digest = Sha256::new();
    io::copy(&mut library, &mut digest)
        .unwrap_or_else(|error| panic!("Cannot read {}: {error}", path.display()));
    assert_eq!(
        format!("{:x}", digest.finalize()),
        "aa6e24bba8f3ee197c2c889d3eb6386e88938e045094ce8b24a7f6605c199a48",
        "SHA-256 mismatch for {}",
        path.display()
    );
    println!("cargo:rustc-env=RUGATK_GKL_LIB={}", path.display());
}
