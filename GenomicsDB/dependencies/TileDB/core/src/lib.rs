//! Local sparse array support for the TileDB revision embedded in GenomicsDB 1.5.5.
pub mod array {
    pub mod array_schema;
}
pub mod codec {
    #[cfg(feature = "fast-deflate")]
    pub mod codec_deflate;
    pub mod codec_filter_delta_encode;
    pub mod codec_gzip;
    pub(crate) mod codec_zstd;
    #[cfg(feature = "fast-inflate")]
    pub(crate) mod codec_inflate;
}
pub mod fragment {
    pub mod book_keeping;
    pub mod read_state;
    pub mod write_state;
}
