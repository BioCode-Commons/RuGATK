//! ReferenceInputArgumentCollection getters for native path specifiers.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, gatk_path_native::GATKPath};
use ruhtsjdk::htsjdk::io::IOPath;
use std::path::Path;

pub trait ReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&GATKPath<'_>>;

    /// Java uses getURI().getPath(). A relative local argument has an
    /// absolute URI path, while an opaque URI has no path component.
    fn getReferenceFileName(&self) -> Option<&str> {
        self.getReferenceSpecifier().and_then(|spec| spec.path.getURIPath())
    }

    /// The provider path can remain relative. Resolve it only when needed.
    fn getReferencePath(&self) -> HtsResult<Option<&Path>> {
        self.getReferenceSpecifier().map(GATKPath::toPath).transpose()
    }
}
