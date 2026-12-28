//! Scoped BGZF output policy for the local GATK commands.
//! Only the writer chooses the block boundary. A copied BGZF member
//! must never be unpacked and re-encoded merely to change its level.

#![cfg_attr(feature = "htsjdk-jni", allow(dead_code))]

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

/// GKL's native loader needs a directory at the java.io.tmpdir property.
/// The Intel factory then constructs java.util.zip.Deflater, distinct from
/// HTSJDK's explicit libdeflate option. Preserve the writer's BGZF boundary.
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
