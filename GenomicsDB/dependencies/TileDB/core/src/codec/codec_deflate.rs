//! New local imports can use the same libdeflater release as RuHTSJDK.
//! Only the encoder changes. Every tile remains an independent zlib member.
use libdeflater::{CompressionLvl, Compressor};
use std::io;

pub(crate) struct Deflater(Compressor);
impl Deflater {
    pub fn new(level: i32) -> io::Result<Self> {
        let level = CompressionLvl::new(level)
            .map_err(|_| io::Error::other("Invalid tile compression level"))?;
        Ok(Self(Compressor::new(level)))
    }
    pub fn encode(
        &mut self,
        bytes: &[u8],
        out: &mut Vec<u8>,
        window: &mut usize,
    ) -> io::Result<usize> {
        // The allocation can hold a larger initialized prefix after zlib.
        // Give libdeflate the same output window as the truncating writer.
        let bound = self.0.zlib_compress_bound(bytes.len()).max(*window);
        if bound > out.len() {
            out.try_reserve(bound - out.len())
                .map_err(io::Error::other)?;
            out.resize(bound, 0);
        }
        *window = bound;
        self.0
            .zlib_compress(bytes, &mut out[..bound])
            .map_err(|_| io::Error::other("Could not encode zlib tile"))
    }
}
