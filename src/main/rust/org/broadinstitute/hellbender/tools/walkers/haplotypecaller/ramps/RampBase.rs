//! Shared local paths and entry names for RampedHaplotypeCaller.
#![allow(non_snake_case)]
use crate::simple_interval::SimpleInterval;
use std::{
    fs::File,
    io::{self, Read, Write},
    path::{Path, PathBuf},
};

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum Type {
    OffRamp,
    OnRamp,
}

pub struct RampBase {
    pub(crate) file: PathBuf,
    kind: Type,
}
impl RampBase {
    pub fn new(filename: &Path, kind: Type) -> Self {
        Self {
            file: filename.to_owned(),
            kind,
        }
    }
    pub fn getType(&self) -> Type {
        self.kind
    }

    pub fn getLocFilenameSuffix(loc: &SimpleInterval) -> String {
        format!("{}-{}-{}", loc.getContig(), loc.getStart(), loc.getEnd())
    }

    /// The Java method uses absolute paths and literal String.replace,
    /// including any occurrence of ".bam" in the parent directory.
    pub fn getBamIndexPath(bamPath: &Path) -> io::Result<PathBuf> {
        let abs = if bamPath.is_absolute() {
            bamPath.to_owned()
        } else {
            std::env::current_dir()?.join(bamPath)
        };
        let text = abs.to_str().ok_or(io::ErrorKind::InvalidData)?;
        Ok(PathBuf::from(text.replace(".bam", ".bai")))
    }

    pub fn copyStreamToPath(mut input: impl Read, outPath: &Path) -> io::Result<()> {
        let mut out = File::create(outPath)?;
        io::copy(&mut input, &mut out)?;
        out.flush()
    }

    pub fn getReadSuppName(name: &str, supp: bool) -> String {
        format!("{name},{}", u8::from(supp))
    }
}
