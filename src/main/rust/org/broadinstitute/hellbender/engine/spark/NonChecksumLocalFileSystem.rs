//! GATK 4.7.0.0 local Spark filesystem with checksum reading and writing disabled.
#![allow(non_snake_case)]
use std::{
    ffi::OsString,
    fs::{self, File},
    io::{self, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};

/// Native counterpart of the LocalFileSystem configured by SparkContextFactory.
/// Hadoop writes partition files through this layer. Disq explicitly unwraps
/// LocalFileSystem for its final merge, so those writes use std::fs directly.
#[derive(Clone, Copy, Debug, Default)]
pub struct NonChecksumLocalFileSystem;

/// Permissions of newly created local Spark output. Hadoop applies its own
/// filesystem umask to 0666 for files and 0777 for directories. The process
/// umask is left untouched, including during concurrent writes.
#[derive(Clone, Copy)]
pub(crate) struct OutputPermissions(u32);

impl OutputPermissions {
    pub(crate) const PROPERTY: &'static str = "spark.hadoop.fs.permissions.umask-mode";

    pub(crate) fn getUMask(value: Option<&str>) -> Result<Self, String> {
        let Some(raw) = value else { return Ok(Self(0o022)) };
        let text = raw.trim_matches(|c: char| c.is_ascii_whitespace() || c == '\u{b}');
        // Hadoop tests the symbolic pattern first. A leading '+' therefore
        // enters that branch even if the next character is a digit.
        let mask = if text.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            let bytes = text.as_bytes();
            if bytes.len() >= 3 && bytes.iter().all(|c| matches!(c, b'0'..=b'7'))
                && bytes[..bytes.len()-3].iter().all(|&c| c == b'0') {
                u32::from_str_radix(&text[bytes.len()-3..], 8).ok()
            } else {
                None
            }
        } else {
            Self::symbolicPermissions(text).map(|mode| 0o777 ^ mode)
        };
        mask.map(Self).ok_or_else(|| format!(
            "java.lang.IllegalArgumentException: Unable to parse configuration fs.permissions.umask-mode with value {raw} as octal or symbolic umask."
        ))
    }

    // PermissionParser keeps only the last operator and bits for each
    // class, then combines them with mode zero. UmaskParser complements
    // the resulting permissions. Spark already splits the key at '='.
    fn symbolicPermissions(s: &str) -> Option<u32> {
        let mut chars = s.bytes().peekable();
        let mut mode = 0;
        loop {
            let mut who = 0;
            while let Some(c) = chars.next_if(|b| matches!(b, b'u' | b'g' | b'o' | b'a')) {
                who |= match c { b'u' => 0o700, b'g' => 0o070, b'o' => 0o007, _ => 0 };
            }
            if who == 0 { who = 0o777; }
            let mut op = None;
            while let Some(c) = chars.next_if(|b| matches!(b, b'+' | b'-' | b'=')) {
                op = Some(c);
            }
            let remove = op? == b'-';
            let mut bits = 0;
            while let Some(c) = chars.next_if(|b| matches!(b, b'r' | b'w' | b'x')) {
                bits |= match c { b'r' => 0o444, b'w' => 0o222, _ => 0o111 };
            }
            mode &= !who;
            if !remove { mode |= bits & who; }
            let mut comma = false;
            while let Some(c) = chars.next_if(|b| *b == b',' || *b == 0x0b || b.is_ascii_whitespace()) {
                comma |= c == b',';
            }
            if chars.peek().is_none() { return Some(mode); }
            if !comma { return None; }
        }
    }

    pub(crate) fn mkdir(&self, path: &Path) -> io::Result<()> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::{DirBuilderExt, PermissionsExt};
            fs::DirBuilder::new().mode(0o700).create(path)?;
            fs::set_permissions(path, fs::Permissions::from_mode(0o777 & !self.0))
        }
        #[cfg(not(unix))]
        fs::create_dir(path)
    }

    pub(crate) fn mkdirs(&self, path: &Path) -> io::Result<()> {
        if path.as_os_str().is_empty() || path.is_dir() { return Ok(()); }
        if let Some(parent) = path.parent() { self.mkdirs(parent)?; }
        match self.mkdir(path) {
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists && path.is_dir() => Ok(()),
            result => result,
        }
    }

    pub(crate) fn createNew(&self, path: impl AsRef<Path>) -> io::Result<File> {
        let mut options = fs::OpenOptions::new();
        options.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let file = options.open(path.as_ref())?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            file.set_permissions(fs::Permissions::from_mode(0o666 & !self.0))?;
        }
        NonChecksumLocalFileSystem::new().removeChecksum(path.as_ref())?;
        Ok(file)
    }
}

/// ChecksumFileSystem.open retains its seek bounds even with verification off.
#[derive(Debug)]
pub struct FSDataBoundedInputStream {
    input: File,
    fileLen: Option<i64>,
}

impl Read for FSDataBoundedInputStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.input.read(buf)
    }
}

impl FSDataBoundedInputStream {
    fn getFileLength(&mut self) -> io::Result<i64> {
        if let Some(n) = self.fileLen {
            return Ok(n);
        }
        let n = self.input.metadata()?.len() as i64;
        self.fileLen = Some(n);
        Ok(n)
    }

    pub fn getPos(&mut self) -> io::Result<i64> {
        self.input.stream_position().map(|pos| pos as i64)
    }

    pub fn seek(&mut self, pos: i64) -> io::Result<()> {
        if pos > self.getFileLength()? {
            return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "Cannot seek after EOF"));
        }
        if pos < 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Cannot seek to a negative offset",
            ));
        }
        self.input.seek(SeekFrom::Start(pos as u64))?;
        Ok(())
    }

    pub fn skip(&mut self, count: i64) -> io::Result<i64> {
        let pos = self.getPos()?;
        let len = self.getFileLength()?;
        let count = if pos.wrapping_add(count) > len { len - pos } else { count };
        if count <= 0 {
            return Ok(0);
        }
        self.seek(pos.wrapping_add(count))?;
        Ok(count)
    }
}

impl NonChecksumLocalFileSystem {
    pub const CLASS_NAME: &'static str =
        "org.broadinstitute.hellbender.engine.spark.NonChecksumLocalFileSystem";

    pub const fn new() -> Self {
        Self
    }

    pub fn open(&self, path: impl AsRef<Path>) -> io::Result<FSDataBoundedInputStream> {
        let input = File::open(path)?;
        if input.metadata()?.is_dir() {
            return Err(io::Error::new(io::ErrorKind::NotFound, "Is a directory"));
        }
        Ok(FSDataBoundedInputStream { input, fileLen: None })
    }

    pub fn getChecksumFile(&self, path: impl AsRef<Path>) -> PathBuf {
        let path = path.as_ref();
        let mut name = OsString::from(".");
        name.push(path.file_name().unwrap_or_default());
        name.push(".crc");
        path.with_file_name(name)
    }

    pub fn create(&self, path: impl AsRef<Path>, overwrite: bool) -> io::Result<File> {
        let path = path.as_ref();
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent)?;
        }
        self.createNonRecursive(path, overwrite)
    }

    pub fn createNonRecursive(&self, path: impl AsRef<Path>, overwrite: bool) -> io::Result<File> {
        let path = path.as_ref();
        let output = if overwrite {
            File::create(path)?
        } else {
            File::create_new(path)?
        };
        self.removeChecksum(path)?;
        Ok(output)
    }

    fn removeChecksum(&self, path: &Path) -> io::Result<()> {
        // ChecksumFileSystem.create removes an existing sidecar only after
        // the data file was successfully opened. Never create a new one.
        let sidecar = self.getChecksumFile(path);
        if sidecar.try_exists()? {
            fs::remove_file(sidecar)?;
        }
        Ok(())
    }
}
