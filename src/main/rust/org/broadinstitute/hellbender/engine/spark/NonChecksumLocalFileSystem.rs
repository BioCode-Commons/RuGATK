//! Local file creation for the Hadoop output paths implemented by the Spark backend.
#![allow(non_snake_case)]
use std::{fs::{self, File}, io, path::Path};

/// Permissions of newly created local Spark output. Hadoop applies its own
/// filesystem umask to 0666 for files and 0777 for directories. The process
/// umask is left untouched, including during concurrent writes.
#[derive(Clone, Copy)]
pub(crate) struct OutputPermissions(Option<u32>);

impl OutputPermissions {
    // Keep the process default for writers that do not use Hadoop modes.
    pub(crate) const PROCESS: Self = Self(None);
    pub(crate) const PROPERTY: &'static str = "spark.hadoop.fs.permissions.umask-mode";

    pub(crate) fn getUMask(value: Option<&str>) -> Result<Self, String> {
        let Some(raw) = value else { return Ok(Self(Some(0o022))) };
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
        mask.map(|mask| Self(Some(mask))).ok_or_else(|| format!(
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
            let Some(mask) = self.0 else { return fs::create_dir(path); };
            fs::DirBuilder::new().mode(0o700).create(path)?;
            fs::set_permissions(path, fs::Permissions::from_mode(0o777 & !mask))
        }
        #[cfg(not(unix))]
        fs::create_dir(path)
    }

    pub(crate) fn mkdirs(&self, path: &Path) -> io::Result<()> {
        if self.0.is_none() { return fs::create_dir_all(path); }
        if path.as_os_str().is_empty() || path.is_dir() { return Ok(()); }
        if let Some(parent) = path.parent() { self.mkdirs(parent)?; }
        match self.mkdir(path) {
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists && path.is_dir() => Ok(()),
            result => result,
        }
    }

    pub(crate) fn createNew(&self, path: impl AsRef<Path>) -> io::Result<File> {
        let Some(mask) = self.0 else { return File::create_new(path); };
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
            file.set_permissions(fs::Permissions::from_mode(0o666 & !mask))?;
        }
        Ok(file)
    }
}
