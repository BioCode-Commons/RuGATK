//! Ordered cleanup for temporary directory trees owned by one native command.
//! The owning scope replaces a process-wide shutdown hook so one invocation
//! cannot delete another command's temporary files.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    train_variant_annotations_model::TemporaryFiles,
};
use ruhtsjdk::htsjdk::samtools::util::{Log, LogLevel};
use std::{fs, io, path::Path};

struct Directory<'a> {
    path: &'a Path,
    // Pin the original inode until cleanup. A freshly created directory at
    // the same name must not inherit the original registration.
    #[cfg(unix)]
    original: fs::File,
    #[cfg(not(unix))]
    created: std::time::SystemTime,
}

impl<'a> Directory<'a> {
    fn ownedBy(owner: &'a TemporaryFiles) -> Option<Self> {
        let path = owner.directory();
        let metadata = path.symlink_metadata().ok()?;
        if !metadata.is_dir() || path.file_name().is_none() {
            return None;
        }
        let entry = Self {
            path,
            #[cfg(unix)]
            original: fs::File::open(path).ok()?,
            #[cfg(not(unix))]
            created: metadata.created().ok()?,
        };
        entry.matches(&metadata).then_some(entry)
    }

    fn matches(&self, metadata: &fs::Metadata) -> bool {
        if !metadata.is_dir() {
            return false;
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            self.original.metadata().is_ok_and(|original| {
                original.dev() == metadata.dev() && original.ino() == metadata.ino()
            })
        }
        #[cfg(not(unix))]
        {
            metadata.created().is_ok_and(|created| created == self.created)
        }
    }

    fn remove(&self) -> io::Result<()> {
        let metadata = self.path.symlink_metadata()?;
        if self.matches(&metadata) {
            // Keep the original directory-only operation. Never follow a
            // replacement root symlink or traverse symlinks in the tree.
            fs::remove_dir_all(self.path)?;
        }
        Ok(())
    }
}

#[must_use = "Keep the guard until the last consumer of the registered directories exits"]
pub(crate) struct DeleteRecursivelyOnExitPathHook<'a> {
    paths: Option<Vec<Directory<'a>>>,
}

impl<'a> DeleteRecursivelyOnExitPathHook<'a> {
    pub(crate) fn new() -> Self {
        Self { paths: Some(Vec::new()) }
    }

    // Only accept an owner returned by exclusive directory creation. No
    // caller-supplied output path or temporary-directory parent can be added.
    pub(crate) fn add(&mut self, owner: &'a TemporaryFiles) -> HtsResult<()> {
        let paths = self.paths.as_mut().ok_or_else(|| {
            Failure(3, "java.lang.IllegalStateException: Shutdown in progress".into())
        })?;
        if !paths.iter().any(|entry| entry.path == owner.directory()) {
            if let Some(entry) = Directory::ownedBy(owner) {
                paths.push(entry);
            }
        }
        Ok(())
    }

    pub(crate) fn runHooks(&mut self) {
        let Some(paths) = self.paths.take() else { return };
        for entry in paths.into_iter().rev() {
            if let Err(error) = entry.remove() {
                if Log::isEnabled(LogLevel::DEBUG) {
                    Log::getInstance("DeleteRecursivelyOnExitPathHook").debugWithThrowable(
                        &error,
                        [format!("Could not recursively delete {} during shutdown because we encountered the following exception:", entry.path.display())],
                    );
                }
            }
        }
    }
}

impl Drop for DeleteRecursivelyOnExitPathHook<'_> {
    fn drop(&mut self) {
        self.runHooks();
    }
}
