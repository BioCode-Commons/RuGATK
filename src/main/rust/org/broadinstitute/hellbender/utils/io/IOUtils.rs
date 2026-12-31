//! Local paths, buffered output and staged replacement of output files.
use std::{
    fs::{self, File},
    io::ErrorKind,
    path::{Path, PathBuf},
    sync::atomic::{AtomicU64, Ordering},
};

#[path = "IOUtils/extract.rs"]
mod extract;
pub use extract::extractTarGz;
pub(crate) use extract::readTarGzMember;

struct Pending {
    target: PathBuf,
    temp: PathBuf,
    replaced: bool,
    backed_up: bool,
}

impl Drop for Pending {
    fn drop(&mut self) {
        // Preserve the backup if restoring an old file failed.
        if !self.backed_up {
            let _ = fs::remove_dir_all(&self.temp);
        }
    }
}

fn target_path(path: &Path) -> Result<PathBuf, String> {
    match fs::symlink_metadata(path) {
        Ok(_) => {
            let target = fs::canonicalize(path).map_err(|e| format!("{}: {e}", path.display()))?;
            if !target.is_file() {
                return Err(format!(
                    "expected a regular output file: {}",
                    path.display()
                ));
            }
            Ok(target)
        }
        Err(e) if e.kind() == ErrorKind::NotFound => {
            let name = path.file_name().ok_or("missing output file name")?;
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Ok(fs::canonicalize(parent)
                .map_err(|e| format!("{}: {e}", parent.display()))?
                .join(name))
        }
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

fn same_file(left: &Path, right: &Path) -> bool {
    if left == right {
        return true;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(a), Ok(b)) = (fs::metadata(left), fs::metadata(right)) {
            return a.dev() == b.dev() && a.ino() == b.ino();
        }
    }
    false
}

pub(crate) fn write_output_paths<F>(
    paths: &[&Path],
    inputs: &[PathBuf],
    write: F,
) -> Result<(), String>
where
    F: FnOnce(&[PathBuf]) -> Result<(), String>,
{
    static NEXT: AtomicU64 = AtomicU64::new(0);
    let mut stages: Vec<Pending> = Vec::new();
    let mut staged_paths = Vec::new();
    for &path in paths {
        let target = target_path(path)?;
        if inputs.iter().any(|p| same_file(&target, p))
            || stages.iter().any(|s| same_file(&target, &s.target))
        {
            return Err(format!(
                "input or output paths overlap at {}",
                path.display()
            ));
        }
        let temp = loop {
            let id = NEXT.fetch_add(1, Ordering::Relaxed);
            let candidate = target.with_file_name(format!(".rugatk-{}-{id}", std::process::id()));
            match fs::create_dir(&candidate) {
                Ok(()) => break candidate,
                Err(e) if e.kind() == ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("{}: {e}", candidate.display())),
            }
        };
        let stage = Pending {
            target,
            temp,
            replaced: false,
            backed_up: false,
        };
        let new_path = stage.temp.join("new");
        File::create(&new_path).map_err(|e| e.to_string())?;
        if stage.target.exists() {
            File::options()
                .write(true)
                .open(&stage.target)
                .map_err(|e| e.to_string())?;
            let permissions = fs::metadata(&stage.target)
                .map_err(|e| e.to_string())?
                .permissions();
            fs::set_permissions(&new_path, permissions).map_err(|e| e.to_string())?;
        }
        staged_paths.push(new_path);
        stages.push(stage);
    }
    write(&staged_paths)?;
    let install = (|| -> std::io::Result<()> {
        for stage in &mut stages {
            if stage.target.exists() {
                fs::rename(&stage.target, stage.temp.join("old"))?;
                stage.backed_up = true;
            }
            fs::rename(stage.temp.join("new"), &stage.target)?;
            stage.replaced = true;
        }
        Ok(())
    })();
    if let Err(error) = install {
        for stage in stages.iter_mut().rev() {
            if stage.backed_up {
                if fs::rename(stage.temp.join("old"), &stage.target).is_ok() {
                    stage.backed_up = false;
                }
            } else if stage.replaced {
                let _ = fs::remove_file(&stage.target);
            }
        }
        return Err(format!("could not publish output: {error}"));
    }
    for stage in &mut stages {
        stage.backed_up = false;
    }
    Ok(())
}

/// Match GATKPath.hasExtension(".gz") when selecting gzip output.
#[cfg(feature = "gkl-bgzf")]
#[allow(non_snake_case)]
pub(crate) fn makePrintStreamMaybeGzipped(
    path: &Path,
    print: impl FnOnce(&mut std::io::BufWriter<&mut dyn std::io::Write>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    let compressed = path
        .file_name()
        .and_then(|s| s.as_encoded_bytes().last_chunk::<3>())
        .is_some_and(|s| s.eq_ignore_ascii_case(b".gz"));
    write_buffered_stream(path, compressed, print)
}

/// Create or truncate `path` and buffer the bytes written by `print`.
/// Set `compressed` to write gzip regardless of the file extension.
/// Success includes flushing the buffer and finishing any gzip trailer.
/// An error can leave a partial file.
pub fn write_buffered_stream(
    path: &Path,
    compressed: bool,
    print: impl FnOnce(&mut std::io::BufWriter<&mut dyn std::io::Write>) -> std::io::Result<()>,
) -> std::io::Result<()> {
    use rupicard_zlib::gzip::GzipWriter;
    use std::io::{BufWriter, Write};
    let mut file = File::create(path)?;
    if compressed {
        let mut gzip = GzipWriter::new(file, -1)?;
        let mut buffer = BufWriter::with_capacity(65536, &mut gzip as &mut dyn Write);
        print(&mut buffer)?;
        buffer.flush()?;
        drop(buffer);
        gzip.finish()
    } else {
        let mut buffer = BufWriter::new(&mut file as &mut dyn Write);
        print(&mut buffer)?;
        buffer.flush()
    }
}

/// Local subset of IOUtils.getPath. A scheme-less name is a literal
/// filesystem path, including any percent signs. Only a file URI is decoded.
#[allow(non_snake_case)]
pub(crate) fn getLocalPath(raw: &str) -> std::io::Result<std::borrow::Cow<'_, str>> {
    use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
    use std::{borrow::Cow, io};
    let Some((scheme, _)) = raw.split_once(':') else {
        return Ok(Cow::Borrowed(raw));
    };
    if scheme.contains(['/', '?', '#']) {
        return Ok(Cow::Borrowed(raw));
    }
    if !scheme.eq_ignore_ascii_case("file") {
        return Err(io::Error::new(io::ErrorKind::Unsupported, "Expected a local file path"));
    }
    let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidInput, msg.to_owned());
    let parsed = HtsPath::new(raw).map_err(|e| invalid(e.getMessage()))?;
    // HtsPath can fall back to a literal filename on malformed URI syntax.
    // A file: argument must never be redirected to a relative file this way.
    if parsed.getURI() != raw {
        return Err(invalid("Malformed local file URI"));
    }
    let path = parsed.toPath().map_err(|e| invalid(e.getMessage()))?;
    if !path.is_absolute() {
        return Err(invalid("URI is not hierarchical"));
    }
    let name = path.to_str().ok_or_else(|| invalid("Non-UTF8 local file URI"))?;
    Ok(Cow::Owned(name.to_owned()))
}

/// Decode a single UTF-8 form value with RuHTSJDK's URLDecoder. Protect
/// literal delimiters and whitespace against GFF3 splitting and trimming.
#[allow(non_snake_case)]
pub(crate) fn urlDecode(value: &str) -> crate::failure::HtsResult<String> {
    use ruhtsjdk::htsjdk::tribble::gff::Gff3Codec;
    use std::fmt::Write;
    let mut encoded=String::with_capacity(value.len());
    for c in value.chars() {
        if c == ',' || c <= ' ' {
            write!(&mut encoded, "%{:02X}", c as u8).unwrap();
        } else { encoded.push(c); }
    }
    let mut parts=Gff3Codec::decodeAttributeValue(&encoded)
        .map_err(|e| crate::queryname_sam::exception("java.lang.IllegalArgumentException",e))?;
    Ok(parts.pop().expect("split of a single value is nonempty"))
}
