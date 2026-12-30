//! BWA image creation, mapping and lifetime through the pinned plain C library.
//! librugatk_bwa.so contains BWA cb950614ce7217788780b9a8d445c64cd4d8f62e
//! and the 1.0.4 image codec, with no Java/JNI translation unit or runtime.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    queryname_sam::exception,
};
use ruhtsjdk::htsjdk::samtools::util::BlockCompressedOutputStream;
use std::{
    ffi::{c_char, c_int, c_void, CString},
    fs::{self, DirBuilder, File, OpenOptions},
    io::Read,
    os::{fd::AsRawFd, unix::fs::DirBuilderExt},
    path::{Path, PathBuf},
    sync::Mutex,
};

mod release {
    include!(concat!(env!("CARGO_MANIFEST_DIR"), "/integrations/bwa/release.rs"));
}

pub struct BwaMemIndex {
    indexImageFile: String,
    refContigNames: Vec<String>,
    state: Mutex<State>,
}

// The JVM wrapper ignores both boolean return values. Preserve that behavior.
// The C library also uses process-global state while constructing an index.
static INDEX_LOCK: Mutex<()> = Mutex::new(());

#[track_caller]
fn error(class: &str, message: impl std::fmt::Display) -> Failure {
    exception(
        &format!("org.broadinstitute.hellbender.utils.bwa.{class}"),
        message,
    )
}

struct TemporaryIndex(PathBuf);

impl Drop for TemporaryIndex {
    fn drop(&mut self) {
        for suffix in ["amb", "ann", "bwt", "pac", "sa"] {
            let _ = fs::remove_file(self.0.join(format!("index.{suffix}")));
        }
        let _ = fs::remove_dir(&self.0);
    }
}

impl BwaMemIndex {
    fn assertLooksLikeFastaFile(fasta: &str) -> HtsResult<()> {
        if !fasta.ends_with(".fasta") && !fasta.ends_with(".fa") {
            return Err(exception("java.lang.IllegalArgumentException", format!(
                "the fasta file provided '{fasta}' does not have any of the standard fasta extensions: .fasta, .fa"
            )));
        }
        let mut head = [0; 4092 * 3];
        let n = File::open(fasta)
            .and_then(|mut f| f.read(&mut head))
            .unwrap_or(0);
        if n == 0 {
            return Err(error(
                "CouldNotReadReferenceException",
                format!(
                "cannot read the reference file '{fasta}': input file unreachable or not a file"
            ),
            ));
        }
        // Java Character.isSpaceChar (Zs, Zl and Zp), not isWhitespace.
        let text = String::from_utf8_lossy(&head[..n]);
        let first = text.chars().take(4092).find(|&c| {
            !matches!(
                c,
                ' ' | '\u{a0}' | '\u{1680}' | '\u{2000}'
                    ..='\u{200a}' | '\u{2028}' | '\u{2029}' | '\u{202f}' | '\u{205f}' | '\u{3000}'
            )
        });
        if first.is_some_and(|c| c != '>') {
            // The two-argument Java constructor discards its detail string.
            return Err(error(
                "InvalidFileFormatException",
                format!("file {fasta}: invalid format"),
            ));
        }
        Ok(())
    }

    fn assertCanCreateOrOverwriteImageFile(image: &str) -> HtsResult<()> {
        let reject = |msg: &str| {
            error(
                "CouldNotCreateIndexImageException",
                format!("could not create index image '{image}': {msg}"),
            )
        };
        match File::create_new(image) {
            Ok(_) => {
                let _ = fs::remove_file(image);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if !Path::new(image).is_file()
                    || OpenOptions::new().write(true).open(image).is_err()
                {
                    return Err(reject("already exists as a non-regular or unwritable file"));
                }
            }
            Err(e) => {
                let msg = e.to_string();
                return Err(reject(msg.split(" (os error ").next().unwrap_or(&msg)));
            }
        }
        Ok(())
    }

    fn createTempIndexPrefix(tmp: &Path) -> HtsResult<TemporaryIndex> {
        let fail = |_| {
            error(
                "CouldNotCreateIndexException",
                ": failure to create a temporal file",
            )
        };
        let mut id = [0u8; 8];
        File::open("/dev/urandom")
            .and_then(|mut f| f.read_exact(&mut id))
            .map_err(fail)?;
        let dir = tmp.join(format!("temporal-index{}", u64::from_ne_bytes(id)));
        DirBuilder::new().mode(0o700).create(&dir).map_err(fail)?;
        Ok(TemporaryIndex(dir))
    }

    pub(crate) fn createIndexImageFromFastaFile(
        fasta: &str,
        image: &str,
        tmp: &Path,
    ) -> HtsResult<()> {
        Self::assertLooksLikeFastaFile(fasta)?;
        Self::assertCanCreateOrOverwriteImageFile(image)?;
        let dir = Self::createTempIndexPrefix(tmp)?;
        let cpath = |path: &Path| -> HtsResult<CString> {
            let raw = path.as_os_str().as_encoded_bytes();
            // GetStringUTFChars uses modified UTF-8 for supplementary characters.
            if raw.iter().any(|&b| b >= 0xf0) {
                return Err(Failure(69, "BWA paths require BMP characters".into()));
            }
            CString::new(raw).map_err(|e| Failure(69, e.to_string()))
        };
        let fasta = cpath(Path::new(fasta))?;
        let image = cpath(Path::new(image))?;
        let prefix = cpath(&dir.0.join("index"))?;
        let _guard = INDEX_LOCK
            .lock()
            .map_err(|_| Failure(69, "BWA indexing failed".into()))?;
        let lib = Library::open()?;
        let build = lib.symbol(c"rugatk_bwa_index_build")?;
        let create = lib.symbol(c"rugatk_bwa_image_create")?;
        // SAFETY: the runtime digest pins both exported C signatures. Strings,
        // the private temporary directory, and the loaded library live through
        // both calls. Algorithm.AUTO maps to zero in the upstream JNI binding.
        unsafe {
            let build: unsafe extern "C" fn(*const c_char, *const c_char, c_int, c_int) -> c_int =
                std::mem::transmute(build);
            let create: unsafe extern "C" fn(*const c_char, *const c_char) -> c_int =
                std::mem::transmute(create);
            build(fasta.as_ptr(), prefix.as_ptr(), 0, -1);
            create(prefix.as_ptr(), image.as_ptr());
        }
        Ok(())
    }
}

#[link(name = "dl")]
unsafe extern "C" {
    fn dlopen(path: *const c_char, mode: c_int) -> *mut c_void;
    fn dlsym(handle: *mut c_void, name: *const c_char) -> *mut c_void;
    fn dlclose(handle: *mut c_void) -> c_int;
}

struct Library {
    handle: *mut c_void,
    _file: File,
}

impl Library {
    fn open() -> HtsResult<Self> {
        let rejected = || {
            Failure(69, "Keep the pinned librugatk_bwa.so beside gatk-rs, or set RUGATK_BWA_LIB to its absolute path. Build it with integrations/bwa/build-native.sh (no Java/JNI).".into())
        };
        let path = match std::env::var_os("RUGATK_BWA_LIB") {
            Some(path) => {
                let path = PathBuf::from(path);
                if !path.is_absolute() {
                    return Err(rejected());
                }
                path
            }
            None => std::env::current_exe()
                .ok()
                .and_then(|exe| exe.parent().map(|dir| dir.join("librugatk_bwa.so")))
                .ok_or_else(rejected)?,
        };
        let file = File::open(path).map_err(|_| rejected())?;
        let info = file.metadata().map_err(|_| rejected())?;
        if !info.is_file() || info.len() != release::BWA_BYTES {
            return Err(rejected());
        }
        // Reuse RuHTSJDK's library digest check on the same open file, not
        // another lookup of the user-provided pathname.
        let fd = format!("/proc/self/fd/{}", file.as_raw_fd());
        BlockCompressedOutputStream::checkEncoderLibrary(Path::new(&fd), release::BWA_SHA256)
            .map_err(|_| rejected())?;
        let fd = CString::new(fd).expect("numeric file descriptor");
        // SAFETY: the verified file and C string are live. RTLD_NOW | RTLD_LOCAL.
        let handle = unsafe { dlopen(fd.as_ptr(), 2) };
        if handle.is_null() {
            Err(rejected())
        } else {
            Ok(Self {
                handle,
                _file: file,
            })
        }
    }

    fn symbol(&self, name: &std::ffi::CStr) -> HtsResult<*mut c_void> {
        // SAFETY: the library is loaded for the lifetime of self.
        let symbol = unsafe { dlsym(self.handle, name.as_ptr()) };
        if symbol.is_null() {
            Err(Failure(69, format!("Missing native BWA symbol {name:?}")))
        } else {
            Ok(symbol)
        }
    }
}

impl Drop for Library {
    fn drop(&mut self) {
        // SAFETY: we own one dlopen reference. The File drops after dlclose.
        unsafe {
            dlclose(self.handle);
        }
    }
}

// jnibwa.h in the same pinned gatk-bwamem-jni release. These symbols use
// plain C calling conventions and descriptor ownership, not Java objects.
type OpenIndex = unsafe extern "C" fn(c_int) -> *mut c_void;
type DestroyIndex = unsafe extern "C" fn(*mut c_void) -> c_int;
type ContigNames = unsafe extern "C" fn(*mut c_void, *mut usize) -> *mut c_void;

struct MappedIndex {
    handle: std::ptr::NonNull<c_void>,
    destroy: DestroyIndex,
    _library: Library,
}

// SAFETY: the mapping has no thread affinity. The index's mutex serializes
// changes to the handle. The library stays loaded until destruction finishes.
unsafe impl Send for MappedIndex {}

impl Drop for MappedIndex {
    fn drop(&mut self) {
        // SAFETY: a mapping is uniquely owned here. A live lease prevents
        // destruction, and jnibwa_destroyIndex is from the retained library.
        unsafe {
            (self.destroy)(self.handle.as_ptr());
        }
    }
}

struct State {
    index: Option<MappedIndex>,
    users: usize,
}

/// A borrowed reference prevents close() during a native operation.
pub struct IndexLease<'a> {
    owner: &'a BwaMemIndex,
    handle: std::ptr::NonNull<c_void>,
}
impl IndexLease<'_> {
    /// The pointer is borrowed. Never free it or use it beyond this lease.
    pub fn as_ptr(&self) -> *mut c_void {
        self.handle.as_ptr()
    }
}
impl Drop for IndexLease<'_> {
    fn drop(&mut self) {
        self.owner.deRefIndex()
    }
}

// jnibwa_getRefContigNames returns a malloc-owned byte buffer. Its capacity
// includes spare bytes after the last name. Never form a slice over that tail.
struct RefContigNames {
    data: std::ptr::NonNull<u8>,
    size: usize,
    position: usize,
}
impl Drop for RefContigNames {
    fn drop(&mut self) {
        unsafe extern "C" {
            fn free(p: *mut c_void);
        }
        // SAFETY: sole owner of the allocation from jnibwa_getRefContigNames.
        unsafe {
            free(self.data.as_ptr().cast());
        }
    }
}
impl RefContigNames {
    fn take(&mut self, n: usize) -> Option<&[u8]> {
        let end = self.position.checked_add(n)?;
        if end > self.size {
            return None;
        }
        // SAFETY: the pinned ABI initializes this prefix, bounded by the count
        // and the byte length preceding each name. The image must be valid.
        let bytes = unsafe { std::slice::from_raw_parts(self.data.as_ptr().add(self.position), n) };
        self.position = end;
        Some(bytes)
    }
    fn nextInt(&mut self) -> Option<usize> {
        usize::try_from(i32::from_ne_bytes(self.take(4)?.try_into().ok()?)).ok()
    }
    fn decode(&mut self) -> Option<Vec<String>> {
        let n = self.nextInt()?;
        if n > (self.size - 4) / 4 {
            return None;
        }
        let mut names = Vec::with_capacity(n);
        for _ in 0..n {
            let len = self.nextInt()?;
            names.push(String::from_utf8_lossy(self.take(len)?).into_owned());
        }
        Some(names)
    }
}

impl BwaMemIndex {
    /// Load the CLI image from a sealed snapshot. The deployment pins the
    /// SHA-256 of a known-good image in the compatible BWA 1.0.4 codec format.
    /// Never take this digest from a sidecar next to an untrusted input.
    pub(crate) fn openPinnedImage(path: &str) -> HtsResult<Self> {
        use sha2::{Digest, Sha256};
        use std::os::fd::FromRawFd;

        unsafe extern "C" {
            fn memfd_create(name: *const c_char, flags: u32) -> c_int;
            fn fcntl(fd: c_int, cmd: c_int, ...) -> c_int;
        }
        const MFD_CLOEXEC: u32 = 1;
        const MFD_ALLOW_SEALING: u32 = 2;
        const F_ADD_SEALS: c_int = 1033;
        const SEALS: c_int = 1 | 2 | 4 | 8; // SEAL, SHRINK, GROW, WRITE

        let bad = |why: &str| error(
            "CouldNotReadImageException",
            format!("cannot read the image file '{path}': {why}"),
        );
        let unreadable = || bad("is empty or is not readable");
        let mut image = File::open(path).map_err(|_| unreadable())?;
        let info = image.metadata().map_err(|_| unreadable())?;
        if !info.is_file() || info.len() == 0 {
            return Err(unreadable());
        }
        let pin = std::env::var("RUGATK_BWA_INDEX_SHA256").ok()
            .filter(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
            .ok_or_else(|| Failure(69, "RUGATK_BWA_INDEX_SHA256 must pin a trusted BWA 1.0.4-compatible image.".into()))?;
        let snapshot_error = |err: std::io::Error| Failure(69, format!("BWA image snapshot: {err}"));
        // SAFETY: a static NUL-terminated name and supported Linux flags.
        let fd = unsafe { memfd_create(c"bwa-index".as_ptr(), MFD_CLOEXEC | MFD_ALLOW_SEALING) };
        if fd < 0 {
            return Err(snapshot_error(std::io::Error::last_os_error()));
        }
        // SAFETY: memfd_create returned a fresh descriptor, owned only here.
        let mut snapshot = unsafe { File::from_raw_fd(fd) };
        let len = std::io::copy(&mut image.by_ref().take(info.len()), &mut snapshot)
            .map_err(snapshot_error)?;
        if len != info.len() {
            return Err(unreadable());
        }
        // SAFETY: F_ADD_SEALS takes an int bitmask. Seal before authenticating
        // so that no writer can change a byte between verification and mmap.
        if unsafe { fcntl(snapshot.as_raw_fd(), F_ADD_SEALS, SEALS) } < 0 {
            return Err(snapshot_error(std::io::Error::last_os_error()));
        }
        let name = format!("/proc/self/fd/{}", snapshot.as_raw_fd());
        let mut sealed = File::open(&name).map_err(snapshot_error)?;
        let mut digest = Sha256::new();
        std::io::copy(&mut sealed, &mut digest).map_err(snapshot_error)?;
        if !pin.eq_ignore_ascii_case(&format!("{:x}", digest.finalize())) {
            return Err(Failure(69, "BWA image differs from the trusted SHA-256.".into()));
        }
        // SAFETY: only a release image authenticated against the deployment
        // pin reaches C. The sealed inode is retained by the private mapping
        // even after closing the snapshot descriptor.
        let mut index = unsafe { Self::openImage(&name)? };
        index.indexImageFile = path.to_owned();
        Ok(index)
    }

    /// # Safety
    /// The image, when present, must be a valid unmodified index produced
    /// by this exact BWA release. The file must not be changed or truncated
    /// for as long as a mapping is open. The C parser trusts image contents.
    pub(crate) unsafe fn openImage(path: &str) -> HtsResult<Self> {
        use std::os::fd::{FromRawFd, IntoRawFd};
        let bad = |why: &str| {
            error(
                "CouldNotReadImageException",
                format!("cannot read the image file '{path}': {why}"),
            )
        };
        let unreadable = || bad("is empty or is not readable");
        let _lock = INDEX_LOCK
            .lock()
            .map_err(|_| Failure(69, "BWA index lock unavailable".into()))?;
        let library = Library::open()?;
        let mut file = File::open(path).map_err(|_| unreadable())?;
        let metadata = file.metadata().map_err(|_| unreadable())?;
        if !metadata.is_file() || metadata.len() == 0 {
            return Err(unreadable());
        }
        file.read_exact(&mut [0]).map_err(|_| unreadable())?;
        // SAFETY: Library::open pins the library SHA, platform and ABI.
        let (open, destroy, names): (OpenIndex, DestroyIndex, ContigNames) = unsafe {
            (
                std::mem::transmute(library.symbol(c"rugatk_bwa_image_open")?),
                std::mem::transmute(library.symbol(c"rugatk_bwa_image_close")?),
                std::mem::transmute(library.symbol(c"rugatk_bwa_contig_names")?),
            )
        };
        let fd = file.into_raw_fd();
        // SAFETY: the caller provided an immutable genuine image. The native
        // function assumes ownership of fd after fstat succeeds.
        let Some(handle) = std::ptr::NonNull::new(unsafe { open(fd) }) else {
            // SAFETY: a null result is only returned on fstat failure, before close.
            drop(unsafe { File::from_raw_fd(fd) });
            return Err(bad("unable to open bwa-mem index"));
        };
        let index = MappedIndex {
            handle,
            destroy,
            _library: library,
        };
        let mut size = 0;
        // SAFETY: the mapped image remains live, and size is writable.
        let data = unsafe { names(handle.as_ptr(), &mut size) };
        let malformed = || bad("unable to retrieve reference contig names from bwa-mem index");
        let data = std::ptr::NonNull::new(data.cast::<u8>()).ok_or_else(malformed)?;
        let mut buffer = RefContigNames {
            data,
            size,
            position: 0,
        };
        let refContigNames = buffer.decode().ok_or_else(malformed)?;
        Ok(Self {
            indexImageFile: path.to_owned(),
            refContigNames,
            state: Mutex::new(State {
                index: Some(index),
                users: 0,
            }),
        })
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, State> {
        self.state
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }
    pub fn isOpen(&self) -> bool {
        self.lock().index.is_some()
    }
    pub fn getReferenceContigNames(&self) -> &[String] {
        &self.refContigNames
    }
    pub fn refIndex(&self) -> HtsResult<IndexLease<'_>> {
        let mut state = self.lock();
        let handle = state
            .index
            .as_ref()
            .ok_or_else(|| {
                exception(
                    "java.lang.IllegalStateException",
                    format!("Index image {} has been closed", self.indexImageFile),
                )
            })?
            .handle;
        state.users = state
            .users
            .checked_add(1)
            .ok_or_else(|| Failure(69, "Too many active BWA leases".into()))?;
        Ok(IndexLease {
            owner: self,
            handle,
        })
    }
    fn deRefIndex(&self) {
        self.lock().users -= 1;
    }
    pub fn close(&self) -> HtsResult<()> {
        let mut state = self.lock();
        if state.index.is_some() && state.users != 0 {
            return Err(exception(
                "java.lang.IllegalStateException",
                format!(
                    "Index image {} can't be closed:  it's in use.",
                    self.indexImageFile
                ),
            ));
        }
        drop(state.index.take());
        Ok(())
    }
}

#[path = "BwaMemAligner.rs"]
pub mod aligner;
