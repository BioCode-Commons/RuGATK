//! Verify a configured GKL installation without embedding build-host paths.
#[path = "release.rs"]
mod release;
use release::{GKL, GKL_SHA};
use sha2::{Digest, Sha256};
use std::{env, fs::File, io, path::PathBuf};

pub(super) fn build() {
    assert_eq!(env::var("TARGET").unwrap(), "x86_64-unknown-linux-gnu");
    println!("cargo:rerun-if-env-changed=GKL_DIR");
    let Some(dir) = env::var_os("GKL_DIR") else {
        println!("cargo:warning=Install {GKL} beside the executables before using GKL compression");
        return;
    };
    let dir = PathBuf::from(dir);
    assert!(dir.is_absolute(), "GKL_DIR must be absolute");
    let path = dir.join(GKL);
    println!("cargo:rerun-if-changed={}", path.display());
    let mut library = File::open(&path)
        .unwrap_or_else(|error| panic!("Cannot open {}: {error}", path.display()));
    let mut digest = Sha256::new();
    io::copy(&mut library, &mut digest)
        .unwrap_or_else(|error| panic!("Cannot read {}: {error}", path.display()));
    assert_eq!(
        format!("{:x}", digest.finalize()),
        GKL_SHA,
        "SHA-256 mismatch for {}",
        path.display()
    );
}
