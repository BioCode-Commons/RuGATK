//! gatk-bwamem-jni 1.0.4, BwaMemIndex.createIndexImageFromFastaFile only.
//! Calls the original Linux x86-64 binary. It contains BWA commit
//! cb950614ce7217788780b9a8d445c64cd4d8f62e. No BWA algorithm is reimplemented.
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

pub(crate) struct BwaMemIndex;

// The JVM wrapper ignores both boolean return values. Preserve that behavior.
// The C library also uses process-global state while constructing an index.
static INDEX_LOCK: Mutex<()> = Mutex::new(());

#[track_caller]
fn error(class: &str, message: impl std::fmt::Display) -> Failure {
    exception(&format!("org.broadinstitute.hellbender.utils.bwa.{class}"), message)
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
        let n = File::open(fasta).and_then(|mut f| f.read(&mut head)).unwrap_or(0);
        if n == 0 {
            return Err(error("CouldNotReadReferenceException", format!(
                "cannot read the reference file '{fasta}': input file unreachable or not a file"
            )));
        }
        // Java Character.isSpaceChar (Zs, Zl and Zp), not isWhitespace.
        let text = String::from_utf8_lossy(&head[..n]);
        let first = text.chars().take(4092).find(|&c| !matches!(c,
            ' ' | '\u{a0}' | '\u{1680}' | '\u{2000}'..='\u{200a}' | '\u{2028}' |
            '\u{2029}' | '\u{202f}' | '\u{205f}' | '\u{3000}'
        ));
        if first.is_some_and(|c| c != '>') {
            // The two-argument Java constructor discards its detail string.
            return Err(error("InvalidFileFormatException", format!("file {fasta}: invalid format")));
        }
        Ok(())
    }

    fn assertCanCreateOrOverwriteImageFile(image: &str) -> HtsResult<()> {
        let reject = |msg: &str| error("CouldNotCreateIndexImageException",
            format!("could not create index image '{image}': {msg}"));
        match File::create_new(image) {
            Ok(_) => { let _ = fs::remove_file(image); }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                if !Path::new(image).is_file() || OpenOptions::new().write(true).open(image).is_err() {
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
        let fail = |_| error("CouldNotCreateIndexException", ": failure to create a temporal file");
        let mut id = [0u8; 8];
        File::open("/dev/urandom").and_then(|mut f| f.read_exact(&mut id)).map_err(fail)?;
        let dir = tmp.join(format!("temporal-index{}", u64::from_ne_bytes(id)));
        DirBuilder::new().mode(0o700).create(&dir).map_err(fail)?;
        Ok(TemporaryIndex(dir))
    }

    pub(crate) fn createIndexImageFromFastaFile(
        fasta: &str, image: &str, tmp: &Path,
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
        let _guard = INDEX_LOCK.lock().map_err(|_| Failure(69, "BWA indexing failed".into()))?;
        let lib = Library::open()?;
        let build = lib.symbol(c"bwa_idx_build")?;
        let create = lib.symbol(c"jnibwa_createIndexFile")?;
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
        const HASH: &str = "91454971318dc1b7890926964ee7cf12c2933a5267e233f4eabe96ab764c7e41";
        let rejected = || Failure(69, "Set RUGATK_BWA_LIB to the absolute path of GATK 4.7.0.0's original libbwa.Linux.so (gatk-bwamem-jni 1.0.4).".into());
        let path = std::env::var_os("RUGATK_BWA_LIB").map(PathBuf::from)
            .filter(|p| p.is_absolute()).ok_or_else(rejected)?;
        let file = File::open(path).map_err(|_| rejected())?;
        let info = file.metadata().map_err(|_| rejected())?;
        if !info.is_file() || info.len() != 744135 {
            return Err(rejected());
        }
        // Reuse RuHTSJDK's library digest check on the same open file, not
        // another lookup of the user-provided pathname.
        let fd = format!("/proc/self/fd/{}", file.as_raw_fd());
        BlockCompressedOutputStream::checkEncoderLibrary(Path::new(&fd), HASH)
            .map_err(|_| rejected())?;
        let fd = CString::new(fd).expect("numeric file descriptor");
        // SAFETY: the verified file and C string are live. RTLD_NOW | RTLD_LOCAL.
        let handle = unsafe { dlopen(fd.as_ptr(), 2) };
        if handle.is_null() { Err(rejected()) } else { Ok(Self { handle, _file: file }) }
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
        unsafe { dlclose(self.handle); }
    }
}
