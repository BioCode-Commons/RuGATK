//! RuGATK compact tiles. The type byte is outside the set of valid zlib
//! CMF bytes. Each tile stores its transform, the original Adler-32 in
//! network byte order, and one independent checksummed Zstandard frame.
//! The index continues to describe the untransformed tile size.
use super::codec_filter_delta_encode::CodecDeltaEncode;
use std::ffi::c_void;
use std::io::{self, ErrorKind};
use std::ptr::NonNull;

const HEADER: usize = 5;
const COMPRESSION_LEVEL: i32 = 100;
const CHECKSUM_FLAG: i32 = 201;

#[cfg_attr(target_os = "linux", link(name = "libzstd.so.1", kind = "dylib", modifiers = "+verbatim"))]
#[cfg_attr(not(target_os = "linux"), link(name = "zstd"))]
unsafe extern "C" {
    fn ZSTD_createCCtx() -> *mut c_void;
    fn ZSTD_freeCCtx(ctx: *mut c_void) -> usize;
    fn ZSTD_createDCtx() -> *mut c_void;
    fn ZSTD_freeDCtx(ctx: *mut c_void) -> usize;
    fn ZSTD_isError(code: usize) -> u32;
    fn ZSTD_compressBound(len: usize) -> usize;
    fn ZSTD_CCtx_setParameter(ctx: *mut c_void, param: i32, value: i32) -> usize;
    fn ZSTD_compress2(ctx: *mut c_void, dst: *mut u8, cap: usize, src: *const u8, len: usize) -> usize;
    fn ZSTD_decompressDCtx(ctx: *mut c_void, dst: *mut u8, cap: usize, src: *const u8, len: usize) -> usize;
    fn ZSTD_getFrameContentSize(src: *const u8, len: usize) -> u64;
    fn ZSTD_findFrameCompressedSize(src: *const u8, len: usize) -> usize;
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(ErrorKind::InvalidData, message)
}

fn checked(value: usize) -> io::Result<usize> {
    // SAFETY: This is a pure status check on a Zstandard return value.
    if unsafe { ZSTD_isError(value) } != 0 {
        return Err(invalid("Invalid or oversized Zstandard tile"));
    }
    Ok(value)
}

#[cfg(feature = "fast-inflate")]
fn checksum(bytes: &[u8]) -> u32 {
    // SAFETY: bytes is readable for the supplied length. No pointer escapes.
    unsafe { libdeflate_sys::libdeflate_adler32(1, bytes.as_ptr().cast(), bytes.len()) }
}

#[cfg(not(feature = "fast-inflate"))]
fn checksum(bytes: &[u8]) -> u32 {
    use std::ffi::c_ulong;
    #[link(name = "z")]
    unsafe extern "C" {
        fn adler32_z(start: c_ulong, src: *const u8, len: usize) -> c_ulong;
    }
    // SAFETY: bytes is readable for its entire length.
    unsafe { adler32_z(1, bytes.as_ptr(), bytes.len()) as u32 }
}

fn scratch(buf: &mut Vec<u8>, len: usize) -> io::Result<&mut [u8]> {
    if len > buf.len() {
        buf.try_reserve(len - buf.len()).map_err(io::Error::other)?;
        buf.resize(len, 0);
    }
    Ok(&mut buf[..len])
}

#[derive(Clone, Copy, Eq, PartialEq)]
#[repr(u8)]
pub(crate) enum Transform {
    Plain = 0x90,
    Bytes = 0x91,
    Coordinates = 0x95,
    Offsets = 0x96,
}

impl Transform {
    pub(crate) fn select(name: &str, filter: Option<CodecDeltaEncode>, payload: bool) -> Self {
        match filter {
            Some(CodecDeltaEncode::Coordinates) => Self::Coordinates,
            Some(CodecDeltaEncode::Offsets) => Self::Offsets,
            None if !payload && matches!(name, "GQ" | "DP_FORMAT" | "MIN_DP") => Self::Bytes,
            None => Self::Plain,
        }
    }

    fn prepare<'a>(self, src: &'a [u8], tmp: &'a mut Vec<u8>) -> io::Result<&'a [u8]> {
        match self {
            Self::Plain => Ok(src),
            Self::Bytes => {
                let dst = scratch(tmp, src.len())?;
                shuffle(src, dst)?;
                Ok(dst)
            }
            Self::Coordinates => pack::<2>(src, tmp),
            Self::Offsets => pack::<1>(src, tmp),
        }
    }

    fn check_length(self, size: u64, original: usize) -> io::Result<usize> {
        let size = usize::try_from(size).map_err(|_| invalid("Invalid frame extent"))?;
        let valid = match self {
            Self::Plain | Self::Bytes => size == original,
            Self::Coordinates | Self::Offsets => {
                let prefix = original / 8;
                size >= prefix && size - prefix <= original && (size - prefix) % 8 == 0
            }
        };
        if !valid {
            return Err(invalid("Unexpected compact tile extent"));
        }
        Ok(size)
    }
}

// The TileDB filter already computed each delta. Put short signed deltas
// in separate lanes. A 255 byte references the next unmodified little-endian
// word in the spill area, including any large initial offset.
fn pack<'a, const LANES: usize>(src: &[u8], tmp: &'a mut Vec<u8>) -> io::Result<&'a [u8]> {
    if src.len() % (8 * LANES) != 0 {
        return Err(invalid("Partial delta tuple"));
    }
    let prefix = src.len() / 8;
    let count = prefix / LANES;
    let max = prefix.checked_add(src.len()).ok_or_else(|| invalid("Delta size overflow"))?;
    let buf = scratch(tmp, max)?;
    let (bytes, spill) = buf.split_at_mut(prefix);
    let mut pos = 0;
    for (i, tuple) in src.chunks_exact(8 * LANES).enumerate() {
        for (lane, word) in tuple.chunks_exact(8).enumerate() {
            let delta = u64::from_le_bytes(word.try_into().unwrap());
            let value = (delta << 1) ^ 0u64.wrapping_sub(delta >> 63);
            bytes[count * lane + i] = if value < 255 {
                value as u8
            } else {
                spill[pos..pos+8].copy_from_slice(word);
                pos += 8;
                255
            };
        }
    }
    Ok(&buf[..prefix+pos])
}

fn unpack<const LANES: usize>(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    let prefix = dst.len() / 8;
    if dst.len() % (8 * LANES) != 0 || src.len() < prefix {
        return Err(invalid("Partial compact tuple"));
    }
    let count = prefix / LANES;
    let (bytes, mut spill) = src.split_at(prefix);
    for (i, tuple) in dst.chunks_exact_mut(8 * LANES).enumerate() {
        for (lane, word) in tuple.chunks_exact_mut(8).enumerate() {
            let value = u64::from(bytes[count * lane + i]);
            if value == 255 {
                let (literal, rest) = spill.split_at_checked(8).ok_or_else(|| invalid("Missing delta word"))?;
                word.copy_from_slice(literal);
                spill = rest;
            } else {
                let delta = (value >> 1) ^ 0u64.wrapping_sub(value & 1);
                word.copy_from_slice(&delta.to_le_bytes());
            }
        }
    }
    if !spill.is_empty() {
        return Err(invalid("Trailing delta words"));
    }
    Ok(())
}

fn shuffle(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    if src.len() % 4 != 0 || src.len() != dst.len() {
        return Err(invalid("Incomplete four-byte field"));
    }
    let n = src.len() / 4;
    let (a, rest) = dst.split_at_mut(n);
    let (b, rest) = rest.split_at_mut(n);
    let (c, d) = rest.split_at_mut(n);
    for (i, x) in src.chunks_exact(4).enumerate() {
        a[i] = x[0];
        b[i] = x[1];
        c[i] = x[2];
        d[i] = x[3];
    }
    Ok(())
}

fn gather(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    if src.len() % 4 != 0 || src.len() != dst.len() {
        return Err(invalid("Incomplete four-byte field"));
    }
    let n = src.len() / 4;
    let (a, rest) = src.split_at(n);
    let (b, rest) = rest.split_at(n);
    let (c, d) = rest.split_at(n);
    for (i, x) in dst.chunks_exact_mut(4).enumerate() {
        x[0] = a[i];
        x[1] = b[i];
        x[2] = c[i];
        x[3] = d[i];
    }
    Ok(())
}

pub(crate) struct Encoder {
    context: NonNull<c_void>,
    scratch: Vec<u8>,
}

impl Drop for Encoder {
    fn drop(&mut self) {
        // SAFETY: This is the unique owner of the context.
        unsafe { ZSTD_freeCCtx(self.context.as_ptr()) };
    }
}

impl Encoder {
    pub(crate) fn new() -> io::Result<Self> {
        // SAFETY: The context is released by Drop even on a parameter error.
        let codec = Self {
            context: NonNull::new(unsafe { ZSTD_createCCtx() })
                .ok_or_else(|| io::Error::other("Cannot allocate Zstandard encoder"))?,
            scratch: Vec::new(),
        };
        for parameter in [COMPRESSION_LEVEL, CHECKSUM_FLAG] {
            // SAFETY: The live context is exclusively held here.
            checked(unsafe { ZSTD_CCtx_setParameter(codec.context.as_ptr(), parameter, 1) })?;
        }
        Ok(codec)
    }

    pub(crate) fn encode(&mut self, kind: Transform, input: &[u8], out: &mut Vec<u8>) -> io::Result<usize> {
        let src = kind.prepare(input, &mut self.scratch)?;
        // SAFETY: This only calculates the maximum encoded extent.
        let cap = checked(unsafe { ZSTD_compressBound(src.len()) })?;
        let len = cap.checked_add(HEADER).ok_or_else(|| invalid("Tile size overflow"))?;
        let buf = scratch(out, len)?;
        buf[0] = kind as u8;
        buf[1..HEADER].copy_from_slice(&checksum(input).to_be_bytes());
        // SAFETY: The source and output are disjoint, with valid lengths for
        // this call. compress2 starts a new frame using the saved parameters.
        let used = checked(unsafe {
            ZSTD_compress2(self.context.as_ptr(), buf[HEADER..].as_mut_ptr(), cap,
                src.as_ptr(), src.len())
        })?;
        Ok(HEADER + used)
    }
}

pub(crate) struct Decoder {
    context: NonNull<c_void>,
    scratch: Vec<u8>,
}

impl Drop for Decoder {
    fn drop(&mut self) {
        // SAFETY: This is the unique owner of the context.
        unsafe { ZSTD_freeDCtx(self.context.as_ptr()) };
    }
}

impl Decoder {
    pub(crate) fn new() -> io::Result<Self> {
        // SAFETY: A successful allocation is owned by this cursor.
        Ok(Self {
            context: NonNull::new(unsafe { ZSTD_createDCtx() })
                .ok_or_else(|| io::Error::other("Cannot allocate Zstandard decoder"))?,
            scratch: Vec::new(),
        })
    }

    pub(crate) fn decode(&mut self, kind: Transform, input: &[u8], output: &mut [u8]) -> io::Result<(usize,usize)> {
        let (header, frame) = input.split_at_checked(HEADER)
            .ok_or_else(|| invalid("Incomplete compact tile header"))?;
        if header[0] != kind as u8 || frame.len() < 5 || frame[..4] != [0x28, 0xb5, 0x2f, 0xfd] || frame[4] & 4 == 0 {
            return Err(invalid("Unexpected compact tile encoding"));
        }
        let expected = u32::from_be_bytes(header[1..].try_into().unwrap());
        // SAFETY: Both header queries use the complete bounded input span.
        let (extent, size) = unsafe {
            (ZSTD_findFrameCompressedSize(frame.as_ptr(), frame.len()),
             ZSTD_getFrameContentSize(frame.as_ptr(), frame.len()))
        };
        if checked(extent)? != frame.len() {
            return Err(invalid("Trailing bytes in compact tile"));
        }
        // Check the frame length against the independently bounded index
        // before allocating anything. Unknown sizes are rejected as well.
        let len = kind.check_length(size, output.len())?;
        let dst = if kind == Transform::Plain {
            &mut output[..]
        } else {
            scratch(&mut self.scratch, len)?
        };
        // SAFETY: A single verified frame is decoded into a disjoint output
        // buffer with the exact checked capacity. No pointer is retained.
        let written = checked(unsafe {
            ZSTD_decompressDCtx(self.context.as_ptr(), dst.as_mut_ptr(), dst.len(),
                frame.as_ptr(), frame.len())
        })?;
        if written != len {
            return Err(invalid("Incomplete compact tile"));
        }
        match kind {
            Transform::Plain => {}
            Transform::Bytes => gather(&self.scratch[..len], output)?,
            Transform::Coordinates => unpack::<2>(&self.scratch[..len], output)?,
            Transform::Offsets => unpack::<1>(&self.scratch[..len], output)?,
        }
        if checksum(output) != expected {
            return Err(invalid("Compact tile checksum mismatch"));
        }
        Ok((input.len(), output.len()))
    }
}
