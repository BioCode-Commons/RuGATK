//! Result of a completed copy. An unchecked destination has no validity claim.
#![allow(non_snake_case)]

use std::path::{Path, PathBuf};

#[derive(Debug)]
pub struct NioFileCopierWithProgressMeterResults {
    src: PathBuf,
    dest: PathBuf,
    size: i64,
    wasValidationRequested: bool,
    checksum: String,
    checksumAlgorithm: String,
    expectedChecksum: String,
}

impl NioFileCopierWithProgressMeterResults {
    pub(crate) fn new(
        src: PathBuf,
        dest: PathBuf,
        size: i64,
        checksumWasCalculated: bool,
        checksum: String,
        checksumAlgorithm: String,
        expectedChecksum: String,
    ) -> Self {
        Self {
            src,
            dest,
            size,
            wasValidationRequested: checksumWasCalculated,
            checksum,
            checksumAlgorithm,
            expectedChecksum,
        }
    }

    pub fn getSource(&self) -> &Path {
        &self.src
    }

    pub fn getDestination(&self) -> &Path {
        &self.dest
    }

    pub fn getSize(&self) -> i64 {
        self.size
    }

    pub fn wasValidationRequested(&self) -> bool {
        self.wasValidationRequested
    }

    pub fn getChecksum(&self) -> &str {
        &self.checksum
    }

    pub fn getChecksumAlgorithm(&self) -> &str {
        &self.checksumAlgorithm
    }

    pub fn getExpectedChecksum(&self) -> &str {
        &self.expectedChecksum
    }

    pub fn isDestFileValid(&self) -> bool {
        // DatatypeConverter.printHexBinary emits only ASCII hex characters.
        self.wasValidationRequested && self.checksum.eq_ignore_ascii_case(&self.expectedChecksum)
    }
}
