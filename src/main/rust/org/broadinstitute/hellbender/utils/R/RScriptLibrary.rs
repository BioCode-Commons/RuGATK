//! R source archives embedded in GATK 4.7.0.0.
#![allow(non_snake_case)]

use crate::failure::HtsResult;
use crate::resource::{tempDirectory, Resource};
pub use crate::resource::ResourceFile as LibraryFile;
use std::path::Path;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RScriptLibrary {
    GSALIB,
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

    pub fn writeTemp(self) -> HtsResult<LibraryFile> {
        self.writeTempInDirectory(&tempDirectory())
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
        let archive = Resource::new(
            self.getResourcePath(),
            Some("org.broadinstitute.hellbender.utils.R.RScriptLibrary"),
        );
        LibraryFile::write(
            targetDir, prefix, suffix, archive.getPath(), archive.getResourceContentsAsStream()?,
        )
    }
}
