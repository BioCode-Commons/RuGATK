//! R source archives embedded in GATK 4.7.0.0.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    process_controller_base::{gatk, ioReason},
};
use std::{
    fs::{self, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RScriptLibrary {
    GSALIB,
}

/// Keep the archive alive through Rscript execution. The owning scope
/// removes it on return, including errors, in place of Java deleteOnExit.
#[derive(Debug)]
pub struct LibraryFile(PathBuf);

impl AsRef<Path> for LibraryFile {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

impl Drop for LibraryFile {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

impl RScriptLibrary {
    pub const R_LIBRARY_SUFFIX: &'static str = ".tar.gz";

    pub const fn getLibraryName(self) -> &'static str {
        match self {
            Self::GSALIB => "gsalib",
        }
    }

    pub const fn getResourcePath(self) -> &'static str {
        match self {
            Self::GSALIB => "gsalib.tar.gz",
        }
    }

    fn getResourceContents(self) -> &'static [u8] {
        match self {
            Self::GSALIB => include_bytes!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/src/main/resources/org/broadinstitute/hellbender/utils/R/gsalib.tar.gz"
            )),
        }
    }

    pub fn writeTemp(self) -> HtsResult<LibraryFile> {
        #[cfg(target_os = "linux")]
        let tmp = PathBuf::from("/tmp");
        #[cfg(not(target_os = "linux"))]
        let tmp = std::env::temp_dir();
        self.writeTempInDirectory(&tmp)
    }

    pub fn writeTempInDirectory(self, targetDir: &Path) -> HtsResult<LibraryFile> {
        // IOUtils.writeTempResource splits at the last period.
        let (base, extension) = self.getResourcePath().rsplit_once('.').unwrap();
        self.writeArchive(targetDir, &format!("{base}."), &format!(".{extension}"))
    }

    pub fn writeLibraryToTempFile(self, targetDir: &Path) -> HtsResult<LibraryFile> {
        // The library installer keeps the full .tar.gz suffix.
        self.writeArchive(targetDir, self.getLibraryName(), Self::R_LIBRARY_SUFFIX)
    }

    fn writeArchive(self, targetDir: &Path, prefix: &str, suffix: &str) -> HtsResult<LibraryFile> {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let mut options = OpenOptions::new();
        options.create_new(true).write(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        loop {
            let nonce = (u64::from(std::process::id()) << 32) | NEXT.fetch_add(1, Ordering::Relaxed);
            let path = targetDir.join(format!("{prefix}{nonce}{suffix}"));
            let mut file = match options.open(&path) {
                Ok(file) => file,
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(gatk(format!("Cannot create temp file: {}", ioReason(&error)))),
            };
            let archive = LibraryFile(path);
            file.write_all(self.getResourceContents()).map_err(|_| {
                gatk(format!(
                    "Unable to copy resource '{}' to '{}'",
                    self.getResourcePath(),
                    archive.0.display()
                ))
            })?;
            return Ok(archive);
        }
    }
}
