//! Streaming IOUtils.extractTarGz for the public Funcotator distributions.
#![allow(non_snake_case)]

use crate::{failure::{Failure, HtsResult}, variant_walker::native::user};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::io::file::path_uri;
use std::{
    fs::{self, File},
    io::{self, BufReader, Read, Write},
    path::{Component, Path, PathBuf},
};

const BLOCK: usize = 512;
const MAX_METADATA: u64 = 1024 * 1024;

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, reason)
}

fn text(field: &[u8]) -> io::Result<&str> {
    let end = field.iter().position(|&n| n == 0).unwrap_or(field.len());
    std::str::from_utf8(&field[..end]).map_err(|_| invalid("Invalid TAR text"))
}

fn number(field: &[u8]) -> io::Result<u64> {
    // GNU tar switches from octal to big-endian base 256 for large members.
    if field.first() == Some(&0x80) {
        return field[1..].iter().try_fold(0u64, |n, &b| {
            n.checked_mul(256).and_then(|v| v.checked_add(b.into()))
                .ok_or_else(|| invalid("TAR size overflow"))
        });
    }
    let s = text(field)?.trim();
    if s.is_empty() { return Ok(0); }
    u64::from_str_radix(s, 8).map_err(|_| invalid("Invalid TAR number"))
}

#[derive(Default)]
struct Overrides {
    path: Option<String>,
    link: Option<String>,
    size: Option<u64>,
}

impl Overrides {
    fn parsePax(&mut self, mut bytes: &[u8]) -> io::Result<()> {
        // PAX lengths include the length field, space and final line feed.
        // Values are allowed to contain embedded newlines.
        while !bytes.is_empty() {
            let space = bytes.iter().position(|&v| v == b' ')
                .ok_or_else(|| invalid("Missing PAX length"))?;
            let n = std::str::from_utf8(&bytes[..space]).ok()
                .and_then(|s| s.parse::<usize>().ok())
                .filter(|&n| n > space + 2 && n <= bytes.len() && bytes[n - 1] == b'\n')
                .ok_or_else(|| invalid("Invalid PAX record length"))?;
            let item = &bytes[space + 1..n - 1];
            let split = item.iter().position(|&v| v == b'=')
                .ok_or_else(|| invalid("Missing PAX value"))?;
            let value = || std::str::from_utf8(&item[split + 1..])
                .map_err(|_| invalid("Invalid PAX value"));
            match &item[..split] {
                b"path" => self.path = Some(value()?.into()),
                b"linkpath" => self.link = Some(value()?.into()),
                b"size" => self.size = Some(value()?.parse().map_err(|_| invalid("Invalid PAX size"))?),
                key if key.starts_with(b"GNU.sparse.") || key == b"SCHILY.realsize" => {
                    return Err(invalid("Sparse TAR members are unsupported"));
                }
                _ => {}
            }
            bytes = &bytes[n..];
        }
        Ok(())
    }
}

struct Entry {
    name: String,
    link: String,
    kind: u8,
    size: u64,
}

struct Archive<R> {
    input: R,
    global: Overrides,
}

fn padding(input: &mut impl Read, size: u64) -> io::Result<()> {
    let remaining = (BLOCK - (size % BLOCK as u64) as usize) % BLOCK;
    input.read_exact(&mut [0; BLOCK][..remaining])
}

impl<R: Read> Archive<R> {
    fn nextEntry(&mut self) -> io::Result<Option<Entry>> {
        let mut local = Overrides::default();
        loop {
            let mut h = [0u8; BLOCK];
            self.input.read_exact(&mut h)?;
            if h.iter().all(|&b| b == 0) {
                // Exhaust the decoder, including its CRC and size checks.
                io::copy(&mut self.input, &mut io::sink())?;
                return Ok(None);
            }
            let expected = number(&h[148..156])?;
            h[148..156].fill(b' ');
            if h.iter().map(|&n| u64::from(n)).sum::<u64>() != expected {
                return Err(invalid("Invalid TAR header checksum"));
            }

            let kind = h[156];
            let size = number(&h[124..136])?;
            if matches!(kind, b'x' | b'X' | b'g' | b'L' | b'K') {
                if size > MAX_METADATA {
                    return Err(invalid("Oversized TAR metadata"));
                }
                let mut payload = vec![0; size as usize];
                self.input.read_exact(&mut payload)?;
                padding(&mut self.input, size)?;
                match kind {
                    b'L' => local.path = Some(text(&payload)?.into()),
                    b'K' => local.link = Some(text(&payload)?.into()),
                    b'g' => self.global.parsePax(&payload)?,
                    _ => local.parsePax(&payload)?,
                }
                continue;
            }

            let name = match local.path.or_else(|| self.global.path.clone()) {
                Some(path) => path,
                None => {
                    let leaf = text(&h[..100])?;
                    // Old GNU headers use this area for other fields.
                    let prefix = if &h[257..263] == b"ustar\0" {
                        text(&h[345..500])?
                    } else { "" };
                    if prefix.is_empty() { leaf.into() } else { format!("{prefix}/{leaf}") }
                }
            };
            let link = match local.link.or_else(|| self.global.link.clone()) {
                Some(target) => target,
                None => text(&h[157..257])?.into(),
            };
            let size = local.size.or(self.global.size).unwrap_or(size);
            return Ok(Some(Entry { name, link, kind, size }));
        }
    }

    fn copyEntry(&mut self, size: u64, out: &mut impl Write) -> io::Result<()> {
        let written = io::copy(&mut self.input.by_ref().take(size), out)?;
        if written != size {
            return Err(io::Error::new(io::ErrorKind::UnexpectedEof, "Truncated TAR member"));
        }
        out.flush()?;
        padding(&mut self.input, size)
    }
}

// Keep the extraction rooted in the caller's destination. No archive member
// can name an absolute path, escape with '..', or traverse an existing link.
fn relativePath(base: &Path, name: &str) -> io::Result<PathBuf> {
    let mut relative = base.to_owned();
    for part in Path::new(name).components() {
        match part {
            Component::CurDir => {}
            Component::Normal(piece) => relative.push(piece),
            Component::ParentDir if relative.pop() => {}
            _ => return Err(invalid("TAR path outside destination")),
        }
    }
    Ok(relative)
}

fn metadata(path: &Path) -> io::Result<Option<fs::Metadata>> {
    match fs::symlink_metadata(path) {
        Ok(info) => Ok(Some(info)),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

fn ensureParents(root: &Path, relative: &Path) -> io::Result<()> {
    let mut current = root.to_path_buf();
    for component in relative.iter() {
        current.push(component);
        match metadata(&current)? {
            Some(info) if !info.is_dir() => return Err(invalid("Invalid TAR parent directory")),
            Some(_) => {}
            None => fs::create_dir(&current)?,
        }
    }
    Ok(())
}

fn ensurePathIsOkForOutput(path: &Path, overwrite: bool) -> HtsResult<()> {
    if path.exists() {
        let uri = path_uri(path).unwrap_or_else(|_| path.display().to_string());
        if !overwrite {
            return Err(user(format!("Output destination already exists: {uri}")));
        }
        eprintln!("WARN  IOUtils - Overwriting existing output destination: {uri}");
    }
    Ok(())
}

fn openOutput(path: &Path, overwrite: bool) -> io::Result<File> {
    if let Some(info) = metadata(path)? {
        if !overwrite || !info.is_file() {
            return Err(invalid("Refusing to replace TAR output"));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if info.nlink() != 1 {
                return Err(invalid("Refusing to overwrite a multiply linked file"));
            }
        }
        File::options().write(true).truncate(true).open(path)
    } else {
        File::options().write(true).create_new(true).open(path)
    }
}

#[cfg(unix)]
fn createLink(entry: &Entry, root: &Path, rel: &Path, overwrite: bool) -> io::Result<()> {
    let path = root.join(rel);
    let target = if entry.kind == b'2' {
        // A symlink is interpreted relative to its containing directory.
        // Restrict it to relative, in-tree targets without nested symlinks.
        let parent = rel.parent().ok_or_else(|| invalid("Invalid link path"))?;
        let mut resolved = parent.to_owned();
        for part in Path::new(&entry.link).components() {
            match part {
                Component::CurDir => {}
                Component::Normal(piece) => resolved.push(piece),
                Component::ParentDir if resolved.pop() => {}
                _ => return Err(invalid("Invalid symlink target")),
            }
            if metadata(&root.join(&resolved))?.is_some_and(|m| m.is_symlink()) {
                return Err(invalid("Indirect symlink target"));
            }
        }
        PathBuf::from(&entry.link)
    } else {
        // Files.createLink resolves its second argument from the process cwd.
        let target = fs::canonicalize(&entry.link)?;
        if !target.starts_with(root) || !target.is_file() || target == path {
            return Err(invalid("Invalid hard link target"));
        }
        target
    };
    if let Some(info) = metadata(&path)? {
        if !overwrite || !(info.is_file() || info.is_symlink()) {
            return Err(invalid("Cannot replace TAR link"));
        }
        fs::remove_file(&path)?;
    }
    if entry.kind == b'2' {
        std::os::unix::fs::symlink(target, path)
    } else {
        fs::hard_link(target, path)
    }
}

fn extractFilesFromArchiveStream<R: Read>(
    archive: &mut Archive<R>, source: &Path, destDir: &Path, overwrite: bool,
) -> HtsResult<()> {
    let failure = |_: io::Error| user(format!("Could not extract data from: {}",
        path_uri(source).unwrap_or_else(|_| source.display().to_string())));
    let root = fs::canonicalize(destDir).map_err(failure)?;
    let input = fs::canonicalize(source).map_err(failure)?;
    while let Some(mut entry) = archive.nextEntry().map_err(failure)? {
        eprintln!("INFO  IOUtils - Extracting file: {}", entry.name);
        let rel = relativePath(Path::new(""), &entry.name).map_err(failure)?;
        let path = root.join(&rel);
        if path == input {
            return Err(failure(invalid("Member would overwrite the archive")));
        }
        if matches!(entry.kind, 0 | b'0') && entry.name.ends_with('/') {
            entry.kind = b'5';
        }
        if let Some(parent) = rel.parent() {
            ensureParents(&root, parent).map_err(failure)?;
        }
        ensurePathIsOkForOutput(&path, overwrite)?;
        match entry.kind {
            b'5' => ensureParents(&root, &rel).map_err(failure)?,
            0 | b'0' | b'7' => {
                let mut file = openOutput(&path, overwrite).map_err(failure)?;
                archive.copyEntry(entry.size, &mut file).map_err(failure)?;
                continue;
            }
            #[cfg(unix)]
            b'1' | b'2' => createLink(&entry, &root, &rel, overwrite).map_err(failure)?,
            _ => return Err(Failure(69, format!(
                "Unsupported TAR entry type {} for {}", entry.kind, entry.name
            ))),
        }
        archive.copyEntry(entry.size, &mut io::sink()).map_err(failure)?;
    }
    Ok(())
}

pub(crate) fn extractTarGz(source: &Path, destination: &Path, overwrite: bool) -> HtsResult<()> {
    let uri = path_uri(source).unwrap_or_else(|_| source.display().to_string());
    eprintln!("INFO  IOUtils - Extracting data from archive: {uri}");
    let stream = IOUtil::openGzipFileForReading(source)
        .map_err(|_| user(format!("Could not extract data from: {uri}")))?;
    let mut archive = Archive {
        input: BufReader::with_capacity(128 * 1024, stream),
        global: Overrides::default(),
    };
    extractFilesFromArchiveStream(&mut archive, source, destination, overwrite)
}
