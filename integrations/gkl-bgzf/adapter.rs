//! x86-64 GNU/Linux ABI of the two compression libraries in GATK 4.7.0.0.
//! Resolve functions only after checking the release digest. Library handles
//! live as long as the thread's encoders. No JVM, JNI objects or C build shim.
use super::{Level, SAMJDK_COMPRESSION_LEVEL};
use ruhtsjdk::htsjdk::samtools::util::BlockCompressedOutputStream;
use std::{
    cell::RefCell,
    ffi::{c_char, c_int, c_void, CStr, CString},
    io, mem,
    path::PathBuf,
    ptr::{self, NonNull},
};

const GKL: &str = "libgkl_compression.so";
const GKL_SHA: &str = "aa6e24bba8f3ee197c2c889d3eb6386e88938e045094ce8b24a7f6605c199a48";

#[link(name = "dl")]
unsafe extern "C" {
    fn dlopen(name: *const c_char, flags: c_int) -> *mut c_void;
    fn dlsym(handle: *mut c_void, name: *const c_char) -> *mut c_void;
    fn dlclose(handle: *mut c_void) -> c_int;
}

struct Library(NonNull<c_void>);

fn location(file: &str) -> io::Result<PathBuf> {
    let adjacent = std::env::current_exe()?.with_file_name(file);
    #[cfg(feature = "gkl-bgzf")]
    if !adjacent.try_exists()? {
        return Ok(std::path::Path::new(env!("RUGATK_GKL_LIB")).with_file_name(file));
    }
    Ok(adjacent)
}

#[cfg(not(feature = "gkl-bgzf"))]
pub(super) fn installed() -> bool {
    location(GKL).is_ok_and(|p| p.is_file())
}

impl Library {
    fn open(file: &str, hash: &str) -> io::Result<Self> {
        let path = location(file)?;
        BlockCompressedOutputStream::checkEncoderLibrary(&path, hash)?;
        let name = CString::new(path.as_os_str().as_encoded_bytes())?;
        // SAFETY: absolute path, NUL terminated. RTLD_NOW | RTLD_LOCAL |
        // RTLD_DEEPBIND keeps the release's zlib symbols private.
        NonNull::new(unsafe { dlopen(name.as_ptr(), 2 | 8) })
            .map(Self)
            .ok_or_else(|| io::Error::other(format!("Cannot initialize {file}")))
    }

    fn symbol(&self, name: &CStr) -> io::Result<*mut c_void> {
        // SAFETY: a live dlopen handle and a C string are supplied.
        NonNull::new(unsafe { dlsym(self.0.as_ptr(), name.as_ptr()) })
            .map(|p| p.as_ptr())
            .ok_or_else(|| io::Error::other(format!("Missing compression function {name:?}")))
    }
}

impl Drop for Library {
    fn drop(&mut self) {
        // SAFETY: each library is closed once, after the associated encoder.
        unsafe { dlclose(self.0.as_ptr()) };
    }
}

macro_rules! function {
    ($lib:expr, $name:expr, $signature:ty) => {{
        let p = $lib.symbol($name)?;
        // SAFETY: each invocation supplies the C prototype for the named
        // release symbol. x86-64 ELF function pointers have pointer size.
        unsafe { mem::transmute::<*mut c_void, $signature>(p) }
    }};
}

// GKL 0.9.1 igzip_lib.h. The internal state is opaque and never copied.
// Only the stable prefix is accessed. calloc-equivalent storage is aligned
// for the entire stream, including the private state.
const STREAM_BYTES: usize = 82384;
const LEVEL1: u32 = 282624;
const LEVEL2: u32 = 331776;
#[repr(C)]
struct Stream {
    next_in: *const u8,
    avail_in: u32,
    total_in: u32,
    next_out: *mut u8,
    avail_out: u32,
    total_out: u32,
    hufftables: *mut c_void,
    level: u32,
    level_buf_size: u32,
    level_buf: *mut u8,
    end_of_stream: u16,
    flush: u16,
    gzip_flag: u16,
    hist_bits: u16,
    internal_state: [u64; (STREAM_BYTES - 64) / 8],
}

#[repr(C)]
struct ZStream {
    next_in: *const u8,
    avail_in: u32,
    total_in: u64,
    next_out: *mut u8,
    avail_out: u32,
    total_out: u64,
    // zlib owns the remaining fields (message, state, allocator callbacks,
    // opaque data, data type, adler and reserved).
    tail: [u64; 8],
}

const _: () = {
    assert!(mem::size_of::<Stream>() == STREAM_BYTES);
    assert!(mem::align_of::<Stream>() == 8);
    assert!(mem::offset_of!(Stream, internal_state) == 64);
    assert!(mem::offset_of!(Stream, level_buf) == 48);
    assert!(mem::offset_of!(Stream, end_of_stream) == 56);
    assert!(mem::size_of::<ZStream>() == 112);
    assert!(mem::offset_of!(ZStream, total_out) == 40);
};

type Init = unsafe extern "C" fn(*mut Stream);
type Compress = unsafe extern "C" fn(*mut Stream) -> c_int;
type Start = unsafe extern "C" fn(
    *mut ZStream,
    c_int,
    c_int,
    c_int,
    c_int,
    c_int,
    *const c_char,
    c_int,
) -> c_int;
type Deflate = unsafe extern "C" fn(*mut ZStream, c_int) -> c_int;
type End = unsafe extern "C" fn(*mut ZStream) -> c_int;
type Version = unsafe extern "C" fn() -> *const c_char;

struct Gkl {
    init: Init,
    compress: Compress,
    start: Start,
    deflate: Deflate,
    end: End,
    version: Version,
    primary: Box<Stream>,
    spares: Option<Box<[Stream; 4]>>,
    buffer: Box<[u64]>,
    _library: Library,
}

impl Gkl {
    fn new() -> io::Result<Self> {
        let lib = Library::open(GKL, GKL_SHA)?;
        Ok(Self {
            init: function!(lib, c"isal_deflate_stateless_init", Init),
            compress: function!(lib, c"isal_deflate_stateless", Compress),
            start: function!(lib, c"deflateInit2_", Start),
            deflate: function!(lib, c"deflate", Deflate),
            end: function!(lib, c"deflateEnd", End),
            version: function!(lib, c"zlibVersion", Version),
            // SAFETY: Stream consists of integers and nullable raw pointers.
            primary: unsafe { Box::<Stream>::new_zeroed().assume_init() },
            spares: None,
            buffer: vec![0; LEVEL2 as usize / 8].into_boxed_slice(),
            _library: lib,
        })
    }

    // GKL 0.9.1's igzip_icf_body_h1_gr_bt.asm uses bits from the stream
    // address for a match slot at the first byte. Avoid collisions with the
    // initial windows and with the same positions after the 32 KiB
    // distance mask wraps. Each BGZF member is still encoded once.
    #[target_feature(enable = "sse4.2")]
    unsafe fn choose(&mut self, slots: u32, block: &[u8]) -> *mut Stream {
        let primary = ptr::from_mut(self.primary.as_mut());
        use std::arch::x86_64::_mm_crc32_u32;
        let size = block.len() as u32;
        let mask = if slots - 1 > 2 * size {
            u32::MAX >> size.leading_zeros()
        } else {
            slots - 1
        };
        // ISA-L resets the hash history to position zero. The first
        // write can change a match at offsets 0..=2, or 32768..=32770
        // when a stale distance is masked to the previous 32 KiB.
        const HISTORY: usize = 1 << 15;
        let mut keys = [u32::MAX; 6];
        for (chunk, group) in block.chunks(HISTORY).zip(keys.chunks_exact_mut(3)) {
            for (window, key) in chunk.windows(4).zip(group) {
                let bytes = [window[0], window[1], window[2], window[3]];
                *key = _mm_crc32_u32(0, u32::from_le_bytes(bytes)) & mask;
            }
        }
        let mut stream = primary;
        for index in 0..=4 {
            let key = _mm_crc32_u32(0, (stream.addr() >> 16) as u32) & mask;
            if !keys.contains(&key) {
                return stream;
            }
            if index == 4 {
                break;
            }
            // SAFETY: Stream contains only integers and nullable pointers.
            let spares = self
                .spares
                .get_or_insert_with(|| unsafe { Box::<[Stream; 4]>::new_zeroed().assume_init() });
            stream = ptr::from_mut(&mut spares[index]);
        }
        primary
    }

    fn isal(&mut self, level: i32, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
        let (slots, length) = if level == 1 {
            (8192, LEVEL1)
        } else {
            (32768, LEVEL2)
        };
        let stream = if src.len() > 16 && std::is_x86_feature_detected!("sse4.2") {
            // SAFETY: the CPU supports SSE4.2 and the block is at most 64 KiB.
            unsafe { self.choose(slots, src) }
        } else {
            ptr::from_mut(self.primary.as_mut())
        };
        // SAFETY: the chosen stream is exclusively owned by this thread.
        // The aligned scratch buffer fits both levels. ISA-L reads only the
        // input slice and writes at most avail_out bytes during this call.
        unsafe {
            (self.init)(stream);
            (*stream).level = level as u32;
            (*stream).level_buf = self.buffer.as_mut_ptr().cast();
            (*stream).level_buf_size = length;
            (*stream).next_in = src.as_ptr();
            (*stream).avail_in = src.len() as u32;
            (*stream).end_of_stream = 1;
            (*stream).next_out = dst.as_mut_ptr();
            (*stream).avail_out = dst.len() as u32;
            match (self.compress)(stream) {
                -1 => Ok(0), // STATELESS_OVERFLOW, use a stored block
                0 if (*stream).avail_in == 0 => Ok((*stream).total_out as usize),
                _ => Err(io::Error::other("BGZF deflate failed")),
            }
        }
    }

    fn zlib(&self, level: i32, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
        // SAFETY: zlib accepts a zeroed z_stream with null allocators.
        let mut z: ZStream = unsafe { mem::zeroed() };
        // SAFETY: all symbols belong to the same release. The stream remains
        // at its original address until deflateEnd, including on overflow.
        unsafe {
            if (self.start)(
                &mut z,
                level,
                8,
                -15,
                8,
                0,
                (self.version)(),
                mem::size_of::<ZStream>() as c_int,
            ) != 0
            {
                return Err(io::Error::other("BGZF deflate failed"));
            }
            z.next_in = src.as_ptr();
            z.avail_in = src.len() as u32;
            z.next_out = dst.as_mut_ptr();
            z.avail_out = dst.len() as u32;
            let status = (self.deflate)(&mut z, 4); // Z_FINISH
            (self.end)(&mut z);
            match status {
                0 if z.avail_out == 0 => Ok(0),
                1 if z.avail_in == 0 => Ok(z.total_out as usize),
                _ => Err(io::Error::other("BGZF deflate failed")),
            }
        }
    }
}

#[cfg(feature = "htsjdk-libdeflate")]
mod hts {
    use super::*;
    type Alloc = unsafe extern "C" fn(c_int) -> *mut c_void;
    type Free = unsafe extern "C" fn(*mut c_void);
    type Raw = unsafe extern "C" fn(*mut c_void, *const u8, usize, *mut u8, usize) -> usize;

    pub(super) struct Encoder {
        allocate: Alloc,
        free: Free,
        raw: Raw,
        current: Option<(i32, NonNull<c_void>)>,
        _library: Library,
    }

    impl Encoder {
        pub(super) fn new() -> io::Result<Self> {
            let lib = Library::open(
                "libjlibdeflate.so",
                "3d23f7857031f32b592e4b49bb1435e39f81d9f4f937ab83f015f0c546712deb",
            )?;
            Ok(Self {
                allocate: function!(lib, c"libdeflate_alloc_compressor", Alloc),
                free: function!(lib, c"libdeflate_free_compressor", Free),
                raw: function!(lib, c"libdeflate_deflate_compress", Raw),
                current: None,
                _library: lib,
            })
        }

        fn release(&mut self) {
            if let Some((_, p)) = self.current.take() {
                // SAFETY: this allocation belongs to the pinned library, which is still loaded.
                unsafe { (self.free)(p.as_ptr()) };
            }
        }

        pub(super) fn encode(
            &mut self,
            level: i32,
            src: &[u8],
            dst: &mut [u8],
        ) -> io::Result<usize> {
            let p = match self.current {
                Some((old, p)) if old == level => p,
                _ => {
                    self.release();
                    // SAFETY: the level was validated by the caller.
                    let p = NonNull::new(unsafe { (self.allocate)(level) })
                        .ok_or_else(|| io::Error::other("BGZF deflate failed"))?;
                    self.current = Some((level, p));
                    p
                }
            };
            // SAFETY: exclusive compressor and disjoint slices with exact capacities.
            Ok(unsafe {
                (self.raw)(
                    p.as_ptr(),
                    src.as_ptr(),
                    src.len(),
                    dst.as_mut_ptr(),
                    dst.len(),
                )
            })
        }
    }

    impl Drop for Encoder {
        fn drop(&mut self) {
            self.release();
        }
    }
}

thread_local! {
    static CTX: RefCell<Option<Gkl>> = const { RefCell::new(None) };
    #[cfg(feature = "htsjdk-libdeflate")]
    static HTSJDK: RefCell<Option<hts::Encoder>> = const { RefCell::new(None) };
}

fn encode<const HTS: bool>(level: i32, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
    if !(0..=9).contains(&level) || src.len() > 65536 || dst.len() > 65536 {
        return Err(io::Error::other("Invalid BGZF block"));
    }
    let n = if HTS {
        #[cfg(not(feature = "htsjdk-libdeflate"))]
        return Err(io::Error::other("HTSJDK encoder unavailable"));
        #[cfg(feature = "htsjdk-libdeflate")]
        HTSJDK.with_borrow_mut(|slot| {
            if slot.is_none() {
                *slot = Some(hts::Encoder::new()?);
            }
            slot.as_mut().expect("initialized").encode(level, src, dst)
        })?
    } else {
        CTX.with_borrow_mut(|slot| {
            if slot.is_none() {
                *slot = Some(Gkl::new()?);
            }
            let gkl = slot.as_mut().expect("initialized");
            match level {
                1 | 2 => gkl.isal(level, src, dst),
                _ => gkl.zlib(level, src, dst),
            }
        })?
    };
    if n > dst.len() {
        return Err(io::Error::other("BGZF deflate failed"));
    }
    Ok(n)
}
pub(super) fn with_encoder<const HTS: bool, T>(mode: Level, body: impl FnOnce() -> T) -> T {
    match mode {
        Level::Writer => BlockCompressedOutputStream::withScopedBgzfEncoder(encode::<HTS>, body),
        Level::Launcher => BlockCompressedOutputStream::withScopedBgzfEncoder(
            |_, src, dst| encode::<HTS>(SAMJDK_COMPRESSION_LEVEL, src, dst),
            body,
        ),
    }
}
