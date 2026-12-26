//! Scoped BGZF output policy for the local GATK commands.
//! Only the writer chooses the block boundary. A copied BGZF member
//! must never be unpacked and re-encoded merely to change its level.

/// GATKConfig.samjdk_compression_level and the packaged GATK launcher.
pub(crate) const SAMJDK_COMPRESSION_LEVEL: i32 = 2;

#[derive(Clone, Copy)]
pub(crate) enum Level {
    /// Use the level supplied by the stream, including explicit CLI options.
    Writer,
    /// Use the launcher's level for generated members and Tabix indices.
    Launcher,
}

/// Install the encoder once for the entire operation, including writer close.
/// HTSJDK 5 uses the JAR's native libdeflate when GKL is disabled.
/// Builds without a given codec keep RuHTSJDK's own writer for that case.
pub(crate) fn with_compression<T>(mode: Level, use_jdk: bool, body: impl FnOnce() -> T) -> T {
    #[cfg(feature = "gkl-bgzf")]
    {
        if !use_jdk {
            return native::with_encoder::<false, _>(mode, body);
        }
        #[cfg(feature = "htsjdk-libdeflate")]
        return native::with_encoder::<true, _>(mode, body);
    }
    #[cfg(not(feature = "gkl-bgzf"))]
    let _ = (mode, use_jdk);
    #[cfg(not(feature = "htsjdk-libdeflate"))]
    body()
}

#[cfg(feature = "gkl-bgzf")]
mod isal_stream {
    use std::ffi::c_void;

    unsafe extern "C" {
        fn rugatk_isal_spare(owner: *mut c_void, index: u32) -> *mut c_void;
    }

    // GKL 0.9.1's igzip_icf_body_h1_gr_bt.asm uses bits from the stream
    // address for a match slot at the first byte. Avoid collisions with the
    // three initial windows without encoding the member more than once.
    //
    // SAFETY: called only from rugatk_isal, with its exclusive encoder,
    // its primary stream and a readable input buffer of `size` bytes.
    #[unsafe(no_mangle)]
    unsafe extern "C" fn rugatk_select_isal(
        owner: *mut c_void,
        primary: *mut c_void,
        slots: u32,
        src: *const u8,
        size: u32,
    ) -> *mut c_void {
        if size <= 16 || size > 65536 || !std::is_x86_feature_detected!("sse4.2") {
            return primary;
        }
        // SAFETY: the input has at least six bytes, and SSE4.2 is available.
        unsafe { choose(owner, primary, slots, &*src.cast::<[u8; 6]>(), size) }
    }

    #[target_feature(enable = "sse4.2")]
    unsafe fn choose(
        owner: *mut c_void,
        primary: *mut c_void,
        slots: u32,
        prefix: &[u8; 6],
        size: u32,
    ) -> *mut c_void {
        use std::arch::x86_64::_mm_crc32_u32;
        let mask = if slots - 1 > 2 * size {
            u32::MAX >> size.leading_zeros()
        } else {
            slots - 1
        };
        let [a, b, c, d, e, f] = *prefix;
        let keys = [[a, b, c, d], [b, c, d, e], [c, d, e, f]]
            .map(|bytes| _mm_crc32_u32(0, u32::from_le_bytes(bytes)) & mask);
        let mut stream = primary;
        for index in 0..=4 {
            let key = _mm_crc32_u32(0, (stream.addr() >> 16) as u32) & mask;
            if !keys.contains(&key) {
                return stream;
            }
            if index == 4 {
                break;
            }
            // SAFETY: the encoder owns four optional streams and releases
            // them with the primary stream. Only its calling thread uses them.
            stream = unsafe { rugatk_isal_spare(owner, index) };
            if stream.is_null() {
                break;
            }
        }
        primary
    }
}

#[cfg(feature = "gkl-bgzf")]
mod native {
    use super::{Level, SAMJDK_COMPRESSION_LEVEL};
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

    pub(super) fn with_encoder<const HTS: bool, T>(mode: Level, body: impl FnOnce() -> T) -> T {
        match mode {
            Level::Writer => {
                BlockCompressedOutputStream::withScopedBgzfEncoder(encode::<HTS>, body)
            }
            Level::Launcher => BlockCompressedOutputStream::withScopedBgzfEncoder(
                |_, src, dst| encode::<HTS>(SAMJDK_COMPRESSION_LEVEL, src, dst),
                body,
            ),
        }
    }
}
