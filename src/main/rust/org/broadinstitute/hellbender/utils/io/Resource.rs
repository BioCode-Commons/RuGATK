//! Named resources linked into the native executable. Lookup never falls
//! through to a file in the current working directory.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    gatk_exception::GATKException,
    process_controller_base::ioReason,
};
use std::{
    borrow::Cow,
    fs::{self, OpenOptions},
    io::{self, Write},
    path::{Path, PathBuf, MAIN_SEPARATOR_STR},
    sync::atomic::{AtomicU64, Ordering},
};

// Each entry has one source of bytes and one classpath name. Tool-specific
// resources that are linked directly by their consumers stay there.
macro_rules! resources {
    ($($key:ident = $name:literal),+ $(,)?) => {
        $(pub(crate) const $key: &str = $name;)+
        fn embedded(name: &str) -> Option<&'static [u8]> {
            match name {
                $($key => Some(include_bytes!(concat!(
                    env!("CARGO_MANIFEST_DIR"), "/src/main/resources/", $name
                )))),+,
                _ => None,
            }
        }
    };
}

resources!(
    DEFAULT_GATK_CONFIG = "org/broadinstitute/hellbender/utils/config/GATKConfig.properties",
    GSALIB = "org/broadinstitute/hellbender/utils/R/gsalib.tar.gz",
);

#[derive(Clone, Copy, Debug)]
pub struct Resource<'a> {
    path: &'a str,
    relativeClass: Option<&'a str>,
}

impl<'a> Resource<'a> {
    pub const LARGE_RUNTIME_RESOURCES_PATH: &'static str = "large";

    /// Pass the fully qualified class name when resolving package-relative paths.
    pub const fn new(path: &'a str, relativeClass: Option<&'a str>) -> Self {
        Self { path, relativeClass }
    }

    pub const fn getRelativeClass(&self) -> Option<&'a str> {
        self.relativeClass
    }

    pub const fn getPath(&self) -> &'a str {
        self.path
    }

    fn packagePath(&self, separator: &str) -> Cow<'a, str> {
        match self.relativeClass.and_then(|class| class.rsplit_once('.')) {
            Some((package, _)) => {
                let mut name = package.replace('.', separator);
                name.push_str(separator);
                name.push_str(self.path);
                Cow::Owned(name)
            }
            None => Cow::Borrowed(self.path),
        }
    }

    pub fn getFullPath(&self) -> Cow<'a, str> {
        if Path::new(self.path).is_absolute() {
            Cow::Borrowed(self.path)
        } else {
            self.packagePath(MAIN_SEPARATOR_STR)
        }
    }

    /// Each slice implements Read with its own cursor and shares the static bytes.
    pub fn getResourceContentsAsStream(&self) -> HtsResult<&'static [u8]> {
        let Some(class) = self.relativeClass else {
            return embedded(self.path).ok_or_else(|| Failure(3, format!(
                "java.lang.IllegalArgumentException: Resource not found: {}", self.path
            )));
        };
        // Unlike class-loader names, class-relative names may start with '/'.
        let name = match self.path.strip_prefix('/') {
            Some(absolute) => Cow::Borrowed(absolute),
            None => self.packagePath("/"),
        };
        embedded(&name).ok_or_else(|| Failure(3, format!(
            "java.lang.IllegalArgumentException: Resource not found relative to class {class}: {}",
            self.path
        )))
    }

    pub fn getResourceContentsAsFile(resourcePath: &str) -> HtsResult<ResourceFile> {
        let contents = embedded(resourcePath).ok_or_else(|| GATKException::new(format_args!(
            "Null value when trying to read resource.  Cannot find: {resourcePath}"
        )))?;
        ResourceFile::write(
            &tempDirectory(), "tmp_read_resource_", ".config", resourcePath, contents,
        )
    }
}

pub(crate) fn tempDirectory() -> PathBuf {
    #[cfg(target_os = "linux")]
    let tmp = PathBuf::from("/tmp");
    #[cfg(not(target_os = "linux"))]
    let tmp = std::env::temp_dir();
    tmp
}

/// Keep the file through its last consumer and clean it up on error or return.
#[derive(Debug)]
pub struct ResourceFile {
    path: PathBuf,
    // Keep the inode live until cleanup, even if the original name is unlinked.
    #[cfg(unix)]
    owner: fs::File,
}

impl AsRef<Path> for ResourceFile {
    fn as_ref(&self) -> &Path {
        &self.path
    }
}

impl Drop for ResourceFile {
    fn drop(&mut self) {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let Ok(owned) = self.owner.metadata() else { return };
            let Ok(current) = self.path.symlink_metadata() else { return };
            if !current.is_file() || (current.dev(), current.ino()) != (owned.dev(), owned.ino()) {
                return;
            }
        }
        let _ = fs::remove_file(&self.path);
    }
}

impl ResourceFile {
    pub(crate) fn write(
        targetDir: &Path,
        prefix: &str,
        suffix: &str,
        resourcePath: &str,
        contents: &[u8],
    ) -> HtsResult<Self> {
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
                Err(error) => return Err(GATKException::new(format_args!(
                    "Cannot create temp file: {}", ioReason(&error)
                ))),
            };
            let written = file.write_all(contents);
            let output = Self {
                path,
                #[cfg(unix)]
                owner: file,
            };
            #[cfg(not(unix))]
            drop(file);
            written.map_err(|_| GATKException::new(format_args!(
                "Unable to copy resource '{resourcePath}' to '{}'", output.path.display()
            )))?;
            return Ok(output);
        }
    }
}
