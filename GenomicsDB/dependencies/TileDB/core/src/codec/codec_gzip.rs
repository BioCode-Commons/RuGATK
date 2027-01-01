//! TileDB 86e7245, CodecGzip. The data tiles use a zlib wrapper.
//! The fragment book-keeping file uses gzip members instead.
use std::ffi::{c_char, c_int, c_uint, c_ulong, c_void};
use std::io::{self, ErrorKind};
use std::ptr;

const Z_OK: c_int = 0;
const Z_FINISH: c_int = 4;
const Z_STREAM_END: c_int = 1;
const Z_BUF_ERROR: c_int = -5;

// zlib.h z_stream. Initializers check the version and struct size at runtime.
#[repr(C)]
struct Stream {
    next_in: *const u8,
    avail_in: c_uint,
    total_in: c_ulong,
    next_out: *mut u8,
    avail_out: c_uint,
    total_out: c_ulong,
    msg: *const c_char,
    state: *mut c_void,
    zalloc: Option<unsafe extern "C" fn(*mut c_void, c_uint, c_uint) -> *mut c_void>,
    zfree: Option<unsafe extern "C" fn(*mut c_void, *mut c_void)>,
    opaque: *mut c_void,
    data_type: c_int,
    adler: c_ulong,
    reserved: c_ulong,
}

#[link(name = "z")]
unsafe extern "C" {
    fn zlibVersion() -> *const c_char;
    fn inflateInit2_(z: *mut Stream, bits: c_int, version: *const c_char, size: c_int) -> c_int;
    fn deflateInit2_(
        z: *mut Stream,
        level: c_int,
        method: c_int,
        bits: c_int,
        memory: c_int,
        strategy: c_int,
        version: *const c_char,
        size: c_int,
    ) -> c_int;
    fn deflateBound(z: *mut Stream, n: c_ulong) -> c_ulong;
    fn inflate(z: *mut Stream, flush: c_int) -> c_int;
    fn deflate(z: *mut Stream, flush: c_int) -> c_int;
    fn inflateReset(z: *mut Stream) -> c_int;
    fn deflateReset(z: *mut Stream) -> c_int;
    fn inflateEnd(z: *mut Stream) -> c_int;
    fn deflateEnd(z: *mut Stream) -> c_int;
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

pub enum Wrapper {
    Tile,
    BookKeeping,
}

pub struct CodecGzip {
    // zlib refers back to its stream. The pointee must never move.
    decoder: Box<Stream>,
    encoder: Option<Box<Stream>>,
    level: c_int,
    bits: c_int,
}

impl CodecGzip {
    pub fn new(wrapper: Wrapper, level: i32) -> io::Result<Self> {
        if !(-1..=9).contains(&level) {
            return Err(invalid("Invalid TileDB compression level"));
        }
        let bits = match wrapper {
            Wrapper::Tile => 15,
            Wrapper::BookKeeping => 15 + 16,
        };
        let size = std::mem::size_of::<Stream>() as c_int;
        // SAFETY: Stream contains integers, raw pointers and nullable callbacks
        // only. Null allocators select zlib's normal allocation functions.
        unsafe {
            let mut decoder = Box::new(std::mem::zeroed::<Stream>());
            if inflateInit2_(&mut *decoder, bits, zlibVersion(), size) != Z_OK {
                return Err(io::Error::other("Cannot initialize TileDB inflater"));
            }
            Ok(Self {
                decoder,
                encoder: None,
                level,
                bits,
            })
        }
    }

    /// Decode one independent member. Return compressed and plain byte counts.
    /// No read past the member is consumed. The caller supplies a bounded tile.
    pub fn do_decompress_tile(
        &mut self,
        input: &[u8],
        tile: &mut [u8],
    ) -> io::Result<(usize, usize)> {
        let d = &mut *self.decoder;
        let capacity = c_uint::try_from(tile.len()).map_err(|_| invalid("Oversized tile"))?;
        let available = input.len().min(c_uint::MAX as usize) as c_uint;
        // SAFETY: The buffers are disjoint and live for the entire call.
        // No pointers to borrowed storage survive the operation.
        unsafe {
            if inflateReset(d) != Z_OK {
                return Err(invalid("Cannot reset inflater"));
            }
            d.next_in = input.as_ptr();
            d.avail_in = available;
            d.next_out = tile.as_mut_ptr();
            d.avail_out = capacity;
            let status = inflate(d, Z_FINISH);
            d.next_in = ptr::null();
            d.next_out = ptr::null_mut();
            if status == Z_BUF_ERROR && d.avail_out == 0 {
                return Err(io::Error::new(
                    ErrorKind::WriteZero,
                    "Tile exceeds output buffer",
                ));
            }
            if status != Z_STREAM_END || d.avail_in >= available || d.avail_out > capacity {
                return Err(invalid("Invalid, truncated or oversized TileDB member"));
            }
        }
        Ok((
            (available - d.avail_in) as usize,
            (capacity - d.avail_out) as usize,
        ))
    }

    /// Each tile starts with a fresh history. Retain scratch allocations only.
    pub fn do_compress_tile(&mut self, tile: &[u8], out: &mut Vec<u8>) -> io::Result<usize> {
        self.compress::<false>(tile, out)
    }

    #[cfg(feature = "fast-deflate")]
    pub(crate) fn encode_prefix(&mut self, tile: &[u8], out: &mut Vec<u8>) -> io::Result<usize> {
        self.compress::<true>(tile, out)
    }

    fn compress<const KEEP: bool>(&mut self, tile: &[u8], out: &mut Vec<u8>) -> io::Result<usize> {
        let len = c_uint::try_from(tile.len()).map_err(|_| invalid("Oversized tile"))?;
        // A read cursor opens one stream for each attribute. Leave zlib's
        // compression history unallocated until this codec actually writes.
        if self.encoder.is_none() {
            let size = std::mem::size_of::<Stream>() as c_int;
            // SAFETY: As in new, the zeroed stream requests zlib allocators.
            // The Box is installed only after a successful initialization.
            unsafe {
                let mut encoder = Box::new(std::mem::zeroed::<Stream>());
                if deflateInit2_(
                    &mut *encoder,
                    self.level,
                    8,
                    self.bits,
                    8,
                    0,
                    zlibVersion(),
                    size,
                ) != Z_OK
                {
                    return Err(io::Error::other("Cannot initialize TileDB deflater"));
                }
                self.encoder = Some(encoder);
            }
        }
        let e = self.encoder.as_deref_mut().unwrap();
        // SAFETY: deflateBound and deflate operate on the same initialized stream.
        // The output allocation stays valid until the zlib pointers are cleared.
        unsafe {
            if deflateReset(e) != Z_OK {
                return Err(invalid("Cannot reset deflater"));
            }
            let bound = c_uint::try_from(deflateBound(e, len.into()))
                .map_err(|_| invalid("Oversized compressed tile"))?;
            if !KEEP {
                out.clear();
            }
            out.try_reserve((bound as usize).saturating_sub(out.len()))
                .map_err(io::Error::other)?;
            e.next_in = tile.as_ptr();
            e.avail_in = len;
            e.next_out = out.as_mut_ptr();
            e.avail_out = bound;
            let status = deflate(e, Z_FINISH);
            e.next_in = ptr::null();
            e.next_out = ptr::null_mut();
            if status != Z_STREAM_END || e.avail_in != 0 || e.avail_out > bound {
                return Err(invalid("Incomplete TileDB deflate output"));
            }
            // The prefix up to written is initialized by zlib. An existing
            // longer initialized suffix is scratch space for the next encoder.
            // The public entry point cleared the vector, so it still returns
            // exactly the compressed bytes. Never expose uninitialized space.
            let written = (bound - e.avail_out) as usize;
            if written > out.len() {
                out.set_len(written);
            }
            Ok(written)
        }
    }
}

impl Drop for CodecGzip {
    fn drop(&mut self) {
        // SAFETY: Each stored stream has been initialized successfully.
        unsafe {
            inflateEnd(&mut *self.decoder);
            if let Some(encoder) = self.encoder.as_deref_mut() {
                deflateEnd(encoder);
            }
        }
    }
}
