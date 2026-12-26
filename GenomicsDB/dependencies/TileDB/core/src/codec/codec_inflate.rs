//! One independent zlib member per data tile. The high-level libdeflater
//! interface reports only the decoded length, which cannot detect an extra
//! member or trailing garbage within an otherwise valid tile extent.
use libdeflate_sys as sys;
use std::io::{self, ErrorKind};
use std::ptr::NonNull;

pub(crate) struct Inflater(NonNull<sys::libdeflate_decompressor>);

impl Inflater {
    pub(crate) fn new() -> io::Result<Self> {
        // SAFETY: No parameters. This cursor owns the returned decoder.
        let decoder = unsafe { sys::libdeflate_alloc_decompressor() };
        NonNull::new(decoder)
            .map(Self)
            .ok_or_else(|| io::Error::other("Cannot initialize TileDB inflater"))
    }

    /// Return both byte counts for the same extent check as CodecGzip.
    pub(crate) fn do_decompress_tile(
        &mut self,
        input: &[u8],
        tile: &mut [u8],
    ) -> io::Result<(usize, usize)> {
        let mut consumed = 0;
        let mut written = 0;
        // SAFETY: The decoder is exclusively borrowed. Input and output are
        // disjoint, and all four buffers remain valid for the entire call.
        // The library checks the zlib header and Adler-32 before success.
        let status = unsafe {
            sys::libdeflate_zlib_decompress_ex(
                self.0.as_ptr(),
                input.as_ptr().cast(),
                input.len(),
                tile.as_mut_ptr().cast(),
                tile.len(),
                &mut consumed,
                &mut written,
            )
        };
        match status {
            sys::libdeflate_result_LIBDEFLATE_SUCCESS => Ok((consumed, written)),
            sys::libdeflate_result_LIBDEFLATE_INSUFFICIENT_SPACE => Err(io::Error::new(
                ErrorKind::WriteZero,
                "Tile exceeds output buffer",
            )),
            _ => Err(io::Error::new(
                ErrorKind::InvalidData,
                "Invalid, truncated or oversized TileDB member",
            )),
        }
    }
}

impl Drop for Inflater {
    fn drop(&mut self) {
        // SAFETY: Only a successful allocation constructs an Inflater.
        unsafe { sys::libdeflate_free_decompressor(self.0.as_ptr()) }
    }
}
