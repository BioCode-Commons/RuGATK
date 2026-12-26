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
    pub fn encode(&mut self, bytes: &[u8], out: &mut Vec<u8>) -> io::Result<usize> {
        let bound = self.0.zlib_compress_bound(bytes.len());
        if bound > out.len() {
            out.try_reserve(bound - out.len())
                .map_err(io::Error::other)?;
            out.resize(bound, 0);
        }
        self.0
            .zlib_compress(bytes, out)
            .map_err(|_| io::Error::other("Could not encode zlib tile"))
    }
}
