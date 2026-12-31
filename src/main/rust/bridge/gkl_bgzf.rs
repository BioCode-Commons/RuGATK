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
/// Match HTSJDK 5's raw libdeflate calls when GKL is disabled.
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

/// Spark writes the BAM header and records in separate streams. Select one
/// encoder for both so their virtual offsets refer to the actual BGZF blocks.
/// HTSJDK 5's default deflater uses raw libdeflate when GKL is not selected.
pub(crate) fn with_spark_compression<T>(use_jdk: bool, body: impl FnOnce() -> T) -> T {
    use ruhtsjdk::htsjdk::samtools::util::{zip::LibdeflateDeflater, BlockCompressedOutputStream};
    use std::{cell::RefCell, io};

    #[cfg(any(
        feature = "gkl-bgzf",
        all(target_arch = "x86_64", target_os = "linux", target_env = "gnu")
    ))]
    if !use_jdk && native::installed() {
        // A present library must still pass the pinned release check.
        return native::with_encoder::<false, _>(Level::Launcher, body);
    }

    fn encode(_: i32, src: &[u8], dst: &mut [u8]) -> io::Result<usize> {
        thread_local! {
            static CODEC: RefCell<Option<LibdeflateDeflater>> = const { RefCell::new(None) };
        }
        CODEC.with_borrow_mut(|slot| {
            let encoder = match slot {
                Some(encoder) => encoder,
                None => slot.insert(
                    LibdeflateDeflater::new(SAMJDK_COMPRESSION_LEVEL, true)
                        .map_err(io::Error::other)?,
                ),
            };
            encoder.reset();
            encoder.finish();
            encoder.deflate(src, dst)
        })
    }
    BlockCompressedOutputStream::withScopedBgzfEncoder(encode, body)
}

/// Mirror the upstream fallback when the temporary path is not a directory.
/// The Rust zlib port preserves the writer's BGZF boundary in this case.
pub(crate) fn with_temp_path<T>(
    mode: Level,
    use_jdk: bool,
    temp: Option<&std::path::Path>,
    body: impl FnOnce() -> T,
) -> T {
    #[cfg(feature = "gkl-bgzf")]
    if !use_jdk && temp.is_some_and(|path| !path.is_dir()) {
        use ruhtsjdk::htsjdk::samtools::util::BlockCompressedOutputStream;
        fn encode(level: i32, src: &[u8], dst: &mut [u8]) -> std::io::Result<usize> {
            let bytes = rupicard_zlib::gzip::deflate_raw(src, level)?;
            if bytes.len() > dst.len() {
                return Ok(0);
            }
            dst[..bytes.len()].copy_from_slice(&bytes);
            Ok(bytes.len())
        }
        return match mode {
            Level::Writer => BlockCompressedOutputStream::withScopedBgzfEncoder(encode, body),
            Level::Launcher => BlockCompressedOutputStream::withScopedBgzfEncoder(
                |_, src, dst| encode(SAMJDK_COMPRESSION_LEVEL, src, dst),
                body,
            ),
        };
    }
    #[cfg(not(feature = "gkl-bgzf"))]
    let _ = temp;
    with_compression(mode, use_jdk, body)
}

/// An installation of the basic Linux build can supply GKL beside the binary
/// for FASTA output without configuring a native build directory.
pub(crate) fn with_fasta_compression<T>(output: &str, write: impl FnOnce() -> T) -> T {
    if ![".gz", ".gzip", ".bfq"].iter().any(|suffix| output.ends_with(suffix)) {
        return write();
    }
    #[cfg(all(
        not(feature = "gkl-bgzf"),
        target_arch = "x86_64",
        target_os = "linux",
        target_env = "gnu"
    ))]
    if native::installed() {
        return native::with_encoder::<false, _>(Level::Launcher, write);
    }
    with_compression(Level::Launcher, false, write)
}

#[cfg(any(
    feature = "gkl-bgzf",
    all(target_arch = "x86_64", target_os = "linux", target_env = "gnu")
))]
#[path = "../../../../integrations/gkl-bgzf/adapter.rs"]
mod native;
