//! Thread-local native codecs from the GATK 4.7.0.0 JAR.
use ruhtsjdk::htsjdk::samtools::util::BlockCompressedOutputStream;
use std::{
    cell::RefCell,
    ffi::{c_char, c_void, CString},
    io,
    ptr::NonNull,
};
unsafe extern "C" {
    fn rugatk_bgzf_init(path: *const c_char, htsjdk: i32) -> *mut c_void;
    fn rugatk_bgzf_free(ctx: *mut c_void);
    fn rugatk_isal(
        ctx: *mut c_void,
        level: i32,
        src: *const u8,
        len: u32,
        dst: *mut u8,
        cap: u32,
    ) -> i32;
    fn rugatk_deflate(
        ctx: *mut c_void,
        level: i32,
        src: *const u8,
        len: u32,
        dst: *mut u8,
        cap: u32,
    ) -> i32;
    #[cfg(feature = "htsjdk-libdeflate")]
    fn rugatk_htsjdk(
        ctx: *mut c_void,
        level: i32,
        src: *const u8,
        len: u32,
        dst: *mut u8,
        cap: u32,
    ) -> i32;
}
struct Encoder(NonNull<c_void>);
impl Encoder {
    fn new(htsjdk: bool) -> io::Result<Self> {
        let (file, hash) = if htsjdk {
            (
                "libjlibdeflate.so",
                "3d23f7857031f32b592e4b49bb1435e39f81d9f4f937ab83f015f0c546712deb",
            )
        } else {
            (
                "libgkl_compression.so",
                "aa6e24bba8f3ee197c2c889d3eb6386e88938e045094ce8b24a7f6605c199a48",
            )
        };
        let mut path = std::env::current_exe()?;
        path.set_file_name(file);
        if !path.exists() {
            path = std::path::Path::new(env!("RUGATK_GKL_LIB")).with_file_name(file);
        }
        BlockCompressedOutputStream::checkEncoderLibrary(&path, hash)?;
        let name = CString::new(path.as_os_str().as_encoded_bytes())?;
        // SAFETY: name remains live during dlopen. The shim returns a uniquely owned handle.
        let raw = unsafe { rugatk_bgzf_init(name.as_ptr(), i32::from(htsjdk)) };
        NonNull::new(raw)
            .map(Self)
            .ok_or_else(|| io::Error::other(format!("Cannot initialize {file}")))
    }
}
impl Drop for Encoder {
    fn drop(&mut self) {
        // SAFETY: exactly one handle is released for each successful init.
        unsafe { rugatk_bgzf_free(self.0.as_ptr()) }
    }
}
thread_local! {
    static CTX: RefCell<Option<Encoder>> = const { RefCell::new(None) };
    static HTSJDK: RefCell<Option<Encoder>> = const { RefCell::new(None) };
}
fn encode<const HTS: bool>(level: i32, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
    if !(0..=9).contains(&level) || src.len() > 65536 || dst.len() > 65536 {
        return Err(io::Error::other("Invalid BGZF block"));
    }
    let state = if HTS { &HTSJDK } else { &CTX };
    state.with(|slot| {
        let mut handle = slot.borrow_mut();
        if handle.is_none() {
            *handle = Some(Encoder::new(HTS)?);
        }
        let ctx = handle.as_mut().expect("initialized");
        let compress = if matches!(level, 1 | 2) {
            rugatk_isal
        } else {
            rugatk_deflate
        };
        #[cfg(feature = "htsjdk-libdeflate")]
        let compress = if HTS { rugatk_htsjdk } else { compress };
        // SAFETY: validated lengths, disjoint valid slices and a thread-exclusive
        // handle. Neither function accesses the slices after returning.
        let n = unsafe {
            compress(
                ctx.0.as_ptr(),
                level,
                src.as_ptr(),
                src.len() as u32,
                dst.as_mut_ptr(),
                dst.len() as u32,
            )
        };
        if n < 0 || n as usize > dst.len() {
            return Err(io::Error::other("BGZF deflate failed"));
        }
        Ok(n as usize)
    })
}
pub(crate) fn run<T>(body: impl FnOnce() -> T) -> T {
    BlockCompressedOutputStream::withScopedBgzfEncoder(encode::<false>, body)
}
/// With GKL turned off, HTSJDK 5.0.0's default DeflaterFactory uses the
/// JAR's native libdeflate. A JVM configured with samjdk.use_libdeflate=false
/// would instead use java.util.zip.Deflater, which this hook does not model.
#[cfg(feature = "htsjdk-libdeflate")]
pub(crate) fn run_htsjdk<T>(body: impl FnOnce() -> T) -> T {
    BlockCompressedOutputStream::withScopedBgzfEncoder(encode::<true>, body)
}
// Index uses the GATK launcher's compression level, independent of the tool option.
pub(crate) fn index<T>(body: impl FnOnce() -> T) -> T {
    BlockCompressedOutputStream::withScopedBgzfEncoder(
        |_, src, dst| encode::<false>(2, src, dst),
        body,
    )
}

/// HTSJDK's selected compressor at the GATK launcher's BGZF level.
#[cfg(feature = "htsjdk-libdeflate")]
pub(crate) fn index_htsjdk<T>(body: impl FnOnce() -> T) -> T {
    BlockCompressedOutputStream::withScopedBgzfEncoder(
        |_, src, dst| encode::<true>(2, src, dst),
        body,
    )
}
