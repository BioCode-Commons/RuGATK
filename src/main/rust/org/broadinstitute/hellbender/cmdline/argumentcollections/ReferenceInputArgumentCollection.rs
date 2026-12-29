//! Shared reference argument accessors. The decoded URI path and the
//! provider's file-system path can differ, especially for relative paths.
#![allow(non_snake_case)]
use crate::failure::HtsResult;
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use std::path::Path;

pub trait ReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&HtsPath>;

    fn getReferenceFileName(&self) -> Option<&str> {
        self.getReferenceSpecifier().and_then(IOPath::getURIPath)
    }

    fn getReferencePath(&self) -> HtsResult<Option<&Path>> {
        self.getReferenceSpecifier()
            .map(IOPath::toPath)
            .transpose()
            .map_err(crate::gatk_path::inputPathFailure)
    }
}

pub(crate) fn referenceSpecifier(raw: Option<&str>) -> HtsResult<Option<HtsPath>> {
    // The caller has already applied its tagged-argument and null rules.
    // Leave toPath until after the tool's startup checks.
    raw.map(|value| HtsPath::new(value)
        .map_err(|_| crate::gatk_path::argumentFailure("reference", value)))
        .transpose()
}
