//! Native String and local-file overloads of BucketUtils.
//! The original JNI provider configuration remains in BucketUtils.rs.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use ruhtsjdk::htsjdk::{
    io::IOPath,
    samtools::{
        cram::io::CRAMByteReader,
        util::{BlockCompressedInputStream, BlockCompressedStreamConstants, IOUtil, RuntimeIOException},
        FileTruncatedException, SAMFormatException,
    },
};
use rupicard_jdk::java::io::file as javaFile;
use rupicard_zlib::gzip_input::GzipReader;
use std::{
    borrow::Cow,
    fs::{self, File},
    io::{self, BufRead, BufReader, Cursor, ErrorKind, Read},
    path::Path,
};

pub const GCS_PREFIX: &str = "gs://";
pub const HTTP_PREFIX: &str = "http://";
pub const HTTPS_PREFIX: &str = "https://";
pub const HDFS_SCHEME: &str = "hdfs";
pub const HDFS_PREFIX: &str = "hdfs://";
pub const FILE_PREFIX: &str = "file:";

pub fn isGcsUrl(path: &str) -> bool {
    path.starts_with(GCS_PREFIX)
}

pub fn isGcsUrlPath(pathSpec: &dyn IOPath) -> bool {
    pathSpec.getScheme() == "gs"
}

pub fn isEligibleForPrefetching(pathSpec: &dyn IOPath) -> bool {
    isEligibleForPrefetchingScheme(Some(pathSpec.getScheme()))
}

pub fn isEligibleForPrefetchingScheme(scheme: Option<&str>) -> bool {
    matches!(scheme, Some("gs" | "http" | "https"))
}

pub fn isHttpUrl(path: &str) -> bool {
    path.starts_with(HTTP_PREFIX) || path.starts_with(HTTPS_PREFIX)
}

pub fn isHadoopUrl(path: &str) -> bool {
    path.starts_with(HDFS_PREFIX)
}

pub fn isRemoteStorageUrl(path: &str) -> bool {
    isGcsUrl(path) || isHadoopUrl(path) || isHttpUrl(path)
}

pub fn isFileUrl(path: &str) -> bool {
    path.starts_with(FILE_PREFIX)
}

pub fn makeFilePathAbsolute(path: &str) -> HtsResult<Cow<'_, str>> {
    if isRemoteStorageUrl(path) || isFileUrl(path) {
        return Ok(Cow::Borrowed(path));
    }
    javaFile::absolute(Path::new(path)).map(Cow::Owned).map_err(user)
}

// String.split("/") retains internal empty fields, drops all trailing
// empty fields and yields a single empty field for an empty input.
fn components(path: &str) -> Result<(&str, &str), usize> {
    if path.is_empty() {
        return Err(1);
    }
    let trimmed = path.trim_end_matches('/');
    if trimmed.is_empty() {
        return Err(0);
    }
    let (_, rest) = trimmed.split_once('/').ok_or(1usize)?;
    let (_, rest) = rest.split_once('/').ok_or(2usize)?;
    Ok(rest.split_once('/').unwrap_or((rest, "")))
}

fn bucketIndex(length: usize) -> Failure {
    Failure(3, format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index 2 out of bounds for length {length}"
    ))
}

pub fn getBucket(path: &str) -> HtsResult<&str> {
    Ok(components(path).map_err(bucketIndex)?.0)
}

pub fn getPathWithoutBucket(path: &str) -> HtsResult<&str> {
    Ok(components(path).map_err(|length| {
        Failure(3, format!("java.lang.IllegalArgumentException: 3 > {length}"))
    })?.1)
}

pub fn bucketPathToPublicHttpUrl(path: &str) -> HtsResult<String> {
    let (bucket, object) = components(path).map_err(bucketIndex)?;
    Ok(format!("https://storage.googleapis.com/{bucket}/{object}"))
}

// The String overloads call java.io.File for *all* other spellings,
// including "file:" and "http:". No URI decoding takes place here.
pub(crate) fn fileName(path: &str) -> Cow<'_, str> {
    if path.ends_with('/') || path.contains("//") {
        Cow::Owned(javaFile::file_name(path))
    } else {
        Cow::Borrowed(path)
    }
}

fn localName(path: &str) -> HtsResult<Cow<'_, str>> {
    if isGcsUrl(path) || isHadoopUrl(path) {
        return Err(Failure(69, "Native BucketUtils requires a local file or directory.".into()));
    }
    Ok(fileName(path))
}

pub(crate) fn ioMessage(error: &io::Error) -> String {
    if error.kind() == ErrorKind::UnexpectedEof && error.get_ref().is_none() {
        return "java.io.EOFException".into();
    }
    let text = error.to_string();
    if error.raw_os_error().is_some() {
        if let Some((reason, _)) = text.rsplit_once(" (os error ") {
            return reason.to_owned();
        }
    }
    text
}

// These unchecked HTSJDK exceptions are not caught by Java catch(IOException).
pub(crate) fn unchecked(error: &io::Error) -> Option<Failure> {
    let cause = error.get_ref()?;
    let text = if let Some(e) = cause.downcast_ref::<FileTruncatedException>() {
        e.toString()
    } else if let Some(e) = cause.downcast_ref::<SAMFormatException>() {
        e.toString()
    } else if let Some(e) = cause.downcast_ref::<RuntimeIOException>() {
        e.toString()
    } else {
        return None;
    };
    Some(Failure(3, text))
}

fn cannotRead(path: &str, reason: impl std::fmt::Display) -> Failure {
    user(format!("Couldn't read file. Error was: {path} with exception: {reason}"))
}

pub fn openFile(path: &str) -> HtsResult<Box<dyn Read>> {
    let name = localName(path)?;
    if name.contains('\0') {
        return Err(cannotRead(path, "Invalid file path"));
    }
    let openError = |e: io::Error| cannotRead(path, format!("{name} ({})", ioMessage(&e)));
    let file = File::open(&*name).map_err(openError)?;
    // FileInputStream rejects directories at open time, even on Unix.
    if file.metadata().map_err(openError)?.is_dir() {
        return Err(cannotRead(path, format!("{name} (Is a directory)")));
    }
    if !IOUtil::hasBlockCompressedExtension(path) {
        return Ok(Box::new(file));
    }
    openCompressed(file).map_err(|e| {
        unchecked(&e).unwrap_or_else(|| cannotRead(path, ioMessage(&e)))
    })
}

fn openCompressed(file: File) -> io::Result<Box<dyn Read>> {
    const N: usize = BlockCompressedStreamConstants::BLOCK_HEADER_LENGTH;
    let mut stream = BufReader::with_capacity(8192, file);
    let header = stream.fill_buf()?;
    let probe = |bytes: &[u8]| {
        BlockCompressedInputStream::isValidFile(&mut CRAMByteReader::new(bytes))
    };
    if header.len() >= N {
        let blocked = probe(&header[..N])?;
        return makeZippedInputStream(stream, blocked);
    }
    // A short first read is possible even for a complete stream. Replay
    // exactly those bytes used by the header probe, without seeking.
    let mut bytes = Vec::with_capacity(N);
    stream.by_ref().take(N as u64).read_to_end(&mut bytes)?;
    let blocked = probe(&bytes)?;
    makeZippedInputStream(Cursor::new(bytes).chain(stream), blocked)
}

fn makeZippedInputStream(stream: impl Read + 'static, blocked: bool) -> io::Result<Box<dyn Read>> {
    if blocked {
        return Ok(Box::new(BlockCompressedInputStream::withBuffering(stream, false)));
    }
    Ok(Box::new(GzipReader::new(stream, 512)?))
}

pub fn createFile(path: &str) -> HtsResult<File> {
    let name = localName(path)?;
    if name.contains('\0') {
        return Err(user(format!(
            "Could not create file at path:{path} due to Invalid file path"
        )));
    }
    File::create(&*name).map_err(|error| {
        user(format!("Could not create file at path:{path} due to {name} ({})", ioMessage(&error)))
    })
}

// File's Drop discards close errors. Unix can report a delayed I/O error
// on close, and FileOutputStream.close propagates that error to the caller.
#[cfg(unix)]
pub(crate) fn closeFile(out: File) -> io::Result<()> {
    use std::{ffi::c_int, os::fd::IntoRawFd};
    unsafe extern "C" {
        fn close(fd: c_int) -> c_int;
    }
    let fd = out.into_raw_fd();
    // SAFETY: into_raw_fd transfers sole ownership of this descriptor.
    // Never retry close, as another thread could already have reused fd.
    if unsafe { close(fd) } == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

pub fn copyFile(sourcePath: &str, destPath: &str) -> HtsResult<()> {
    let mut input = openFile(sourcePath)?;
    let mut output = createFile(destPath)?;
    let copied = io::copy(&mut input, &mut output).map(|_| ());
    #[cfg(unix)]
    let copied = copied.and(closeFile(output));
    #[cfg(not(unix))]
    drop(output);
    copied.map_err(|e| {
        unchecked(&e).unwrap_or_else(|| Failure(3, format!("java.io.IOException: {}", ioMessage(&e))))
    })
}

pub fn deleteFile(pathToDelete: &str) -> HtsResult<()> {
    let name = localName(pathToDelete)?;
    // java.io.File.delete removes a file, symlink or empty directory.
    let result = match fs::remove_file(&*name) {
        Err(e) if e.kind() == ErrorKind::IsADirectory => fs::remove_dir(&*name),
        result => result,
    };
    result.map_err(|_| Failure(3, format!("java.io.IOException: Unable to delete '{pathToDelete}'")))
}

pub fn fileExists(path: &str) -> HtsResult<bool> {
    // The Java method probes one decoded byte. Even EOF denotes a file
    // that was successfully opened and read.
    let mut input = match openFile(path) {
        Ok(input) => input,
        Err(error) if error.0 == 2 => return Ok(false),
        Err(error) => return Err(error),
    };
    match input.read(&mut [0u8]) {
        Ok(_) => Ok(true),
        Err(e) => match unchecked(&e) {
            Some(error) => Err(error),
            None => Ok(false),
        },
    }
}

pub fn fileSize(path: &str) -> HtsResult<i64> {
    let name = localName(path)?;
    // File.length returns zero on failure and measures compressed bytes.
    Ok(fs::metadata(&*name).map_or(0, |m| m.len() as i64))
}

pub fn dirSize(pathSpecifier: &dyn IOPath) -> HtsResult<i64> {
    // Unlike the String overloads above, Hadoop Path(String) receives
    // getURIString(), including percent escapes. Reject non-local providers.
    let uri = pathSpecifier.getURIString();
    let Some(name) = uri.strip_prefix("file://").or_else(|| uri.strip_prefix("file:"))
        .filter(|name| name.starts_with('/'))
    else {
        return Err(Failure(69, "Native BucketUtils.dirSize requires a local path.".into()));
    };
    let path = Path::new(name);
    let failed = |path: &Path, error: io::Error| {
        let reason = if error.kind() == ErrorKind::NotFound {
            format!("File file:{} does not exist", path.display())
        } else {
            ioMessage(&error)
        };
        user(format!(
            "Failed to determine total input size of {}\n Caused by:{reason}",
            pathSpecifier.getRawInputString(),
        ))
    };
    let status = path.metadata().map_err(|e| failed(path, e))?;
    if !status.is_dir() {
        return Ok(status.len() as i64);
    }
    let mut size = 0i64;
    for entry in fs::read_dir(path).map_err(|e| failed(path, e))? {
        let entry = entry.map_err(|e| failed(path, e))?;
        // Hadoop's local ChecksumFileSystem omits checksum sidecars.
        let fileName = entry.file_name();
        let name = fileName.as_encoded_bytes();
        if name.starts_with(b".") && name.ends_with(b".crc") {
            continue;
        }
        let child = entry.path();
        let status = child.metadata().map_err(|e| failed(&child, e))?;
        if status.is_file() {
            size = size.wrapping_add(status.len() as i64);
        }
    }
    Ok(size)
}
