//! ParallelCopyGCSDirectoryIntoHDFSSpark, with provider-specific GCS and
//! HDFS operations supplied by the runtime. No fallback to local paths.
#![allow(non_snake_case)]

use crate::failure::{Failure, HtsResult};
use std::{
    io::{self, Read, Write},
    sync::atomic::{AtomicBool, AtomicUsize, Ordering},
    thread,
};

pub const SIXTY_FOUR_MIB: usize = 67_108_864;
pub const INPUT_GCS_PATH_LONG_NAME: &str = "input-gcs-path";
pub const OUTPUT_HDFS_DIRECTORY_LONG_NAME: &str = "output-hdfs-directory";
pub const INPUT_GLOB: &str = "input-file-glob";
pub const INPUT_GLOB_ALL_FILES: &str = "*";

/// NIO path components must come from the provider. In particular the last
/// path component can differ from the last substring of the encoded URI.
pub struct ObjectPath {
    pub uri: String,
    pub basename: String,
    pub size: u64,
    pub directory: bool,
}

pub trait CloudStorage: Sync {
    type Channel: Read;
    fn stat(&self, input: &str) -> io::Result<ObjectPath>;
    fn directoryStream(&self, input: &str, glob: &str) -> io::Result<Vec<ObjectPath>>;
    fn openRange(&self, uri: &str, start: u64, length: u64) -> io::Result<Self::Channel>;
}

pub trait HadoopFileSystem: Sync {
    type Output: Write;
    fn normalizedPath(&self, uri: &str) -> io::Result<String>;
    fn exists(&self, directory: &str) -> io::Result<bool>;
    fn mkdirs(&self, directory: &str) -> io::Result<()>;
    fn blockSize(&self) -> io::Result<String>;
    fn createFile(&self, uri: &str) -> io::Result<Self::Output>;
    fn finish(&self, output: Self::Output) -> io::Result<()>;
    fn createNewFile(&self, path: &str) -> io::Result<()>;
    fn concat(&self, target: &str, chunks: &[String]) -> io::Result<()>;
    fn close(&self) -> io::Result<()>;
}

pub struct ParallelCopyGCSDirectoryIntoHDFSSpark<'a> {
    pub inputGCSPath: &'a str,
    pub inputGlob: &'a str,
    pub outputHDFSDirectory: &'a str,
}

struct Chunk {
    file: usize,
    number: usize,
    path: String,
}

fn gatk(error: impl std::fmt::Display) -> Failure {
    Failure(3, format!("org.broadinstitute.hellbender.exceptions.GATKException: {error}"))
}

impl<'a> ParallelCopyGCSDirectoryIntoHDFSSpark<'a> {
    pub fn new(input: &'a str, output: &'a str) -> Self {
        Self { inputGCSPath: input, inputGlob: INPUT_GLOB_ALL_FILES, outputHDFSDirectory: output }
    }

    pub fn runTool<G: CloudStorage, H: HadoopFileSystem>(
        &self, gcs: &G, fs: &H, workers: usize,
    ) -> HtsResult<()> {
        if !self.inputGCSPath.starts_with("gs://") {
            return Err(Failure(2, format!("Input path {} is not a GCS URI", self.inputGCSPath)));
        }
        if !self.outputHDFSDirectory.starts_with("hdfs://") {
            return Err(Failure(2, format!("Output directory {} is not an HDFS URI", self.outputHDFSDirectory)));
        }
        let result = self.transfer(gcs, fs, workers);
        let close = fs.close().map_err(gatk);
        result.and(close)
    }

    fn transfer<G: CloudStorage, H: HadoopFileSystem>(
        &self, gcs: &G, fs: &H, workers: usize,
    ) -> HtsResult<()> {
        let dir = fs.normalizedPath(self.outputHDFSDirectory).map_err(gatk)?;
        if fs.exists(&dir).map_err(gatk)? {
            return Err(Failure(2, format!(
                "Specified output directory {dir} already exists. Please specify a new directory name."
            )));
        }
        fs.mkdirs(&dir).map_err(gatk)?;
        let block = Self::getChunkSize(fs)?;
        let files = self.getGCSFilePathsToCopy(gcs)?;
        let chunks = Self::setupChunks(&dir, block, &files)?;
        if chunks.is_empty() { return Ok(()); }

        // Keep at most one active stream pair per worker. The chunk plan
        // already has numeric order, so completion order never determines
        // the order passed to HDFS concat.
        let index = AtomicUsize::new(0);
        let stop = AtomicBool::new(false);
        thread::scope(|scope| -> HtsResult<()> {
            let mut tasks = Vec::new();
            for _ in 0..workers.max(1).min(chunks.len()) {
                tasks.push(scope.spawn(|| -> HtsResult<()> {
                    let mut buffer = vec![0; block.min(256 * 1024).min(SIXTY_FOUR_MIB as u64) as usize];
                    while !stop.load(Ordering::Relaxed) {
                        let Some(chunk) = chunks.get(index.fetch_add(1, Ordering::Relaxed)) else {
                            break;
                        };
                        let file = &files[chunk.file];
                        if let Err(e) = Self::readChunkToHdfs(gcs, fs, file, chunk, block, &mut buffer) {
                            stop.store(true, Ordering::Relaxed);
                            return Err(gatk(format!("{e}; inputGCSPathFinal = {}", file.uri)));
                        }
                    }
                    Ok(())
                }));
            }
            let mut result = Ok(());
            for task in tasks {
                let outcome = task.join().unwrap_or_else(|_| Err(gatk("Copy worker failed")));
                result = result.and(outcome);
            }
            result
        })?;
        Self::concatenateChunks(&dir, fs, &files, chunks)
    }

    fn getGCSFilePathsToCopy<G: CloudStorage>(&self, gcs: &G) -> HtsResult<Vec<ObjectPath>> {
        let input = self.inputGCSPath;
        let failure = |e: io::Error| {
            if e.kind() == io::ErrorKind::NotFound {
                Failure(2, format!(
                    "Could not locate input path {input}. If you are trying to copy an entire directory, please include a trailing slash on your path."
                ))
            } else { gatk(e) }
        };
        let path = gcs.stat(input).map_err(failure)?;
        if path.directory {
            gcs.directoryStream(input, self.inputGlob).map_err(failure)
        } else {
            if self.inputGlob != INPUT_GLOB_ALL_FILES {
                eprintln!("WARN  ParallelCopyGCSDirectoryIntoHDFSSpark - Input glob {} specified, but input argument was not a directory. Ignoring glob.", self.inputGlob);
            }
            Ok(vec![path])
        }
    }

    pub fn getChunkSize(fs: &impl HadoopFileSystem) -> HtsResult<u64> {
        let raw = fs.blockSize().map_err(gatk)?;
        let n = raw.parse::<i64>().map_err(|_| Failure(3,
            format!("java.lang.NumberFormatException: For input string: \"{raw}\"")))?;
        if n == 0 { return Err(Failure(3, "java.lang.ArithmeticException: / by zero".into())); }
        u64::try_from(n).map_err(|_| Failure(69, "Negative HDFS block size".into()))
    }

    fn setupChunks(dir: &str, block: u64, files: &[ObjectPath]) -> HtsResult<Vec<Chunk>> {
        let mut chunks = Vec::new();
        for (file, source) in files.iter().enumerate() {
            if source.directory { continue; }
            if source.basename.is_empty() || source.basename.contains('/') ||
                matches!(source.basename.as_str(), "." | "..")
            {
                return Err(Failure(69, "Invalid object basename".into()));
            }
            let count = source.size.div_ceil(block);
            if count > i32::MAX as u64 || source.size > i64::MAX as u64 {
                return Err(Failure(69, "GCS object exceeds Spark partition limits".into()));
            }
            for number in 0..count as usize {
                let path = format!("{dir}/{}.chunk.{number}", source.basename);
                chunks.push(Chunk { file, number, path });
            }
        }
        Ok(chunks)
    }

    fn readChunkToHdfs<G: CloudStorage, H: HadoopFileSystem>(
        gcs: &G, fs: &H, file: &ObjectPath, chunk: &Chunk, block: u64, buffer: &mut [u8],
    ) -> io::Result<()> {
        let start = block * chunk.number as u64;
        let length = block.min(file.size - start);
        let mut source = gcs.openRange(&file.uri, start, length)?;
        let mut output = fs.createFile(&chunk.path)?;
        let copy = (|| -> io::Result<()> {
            let mut remaining = length;
            while remaining > 0 {
                let n = remaining.min(buffer.len() as u64) as usize;
                source.read_exact(&mut buffer[..n])?;
                output.write_all(&buffer[..n])?;
                remaining -= n as u64;
            }
            output.flush()
        })();
        copy.and(fs.finish(output))
    }

    fn concatenateChunks(
        dir: &str, fs: &impl HadoopFileSystem, files: &[ObjectPath], chunks: Vec<Chunk>,
    ) -> HtsResult<()> {
        let mut chunks = chunks.into_iter().peekable();
        let mut paths = Vec::new();
        for (file, source) in files.iter().enumerate() {
            if source.directory { continue; }
            let out = format!("{dir}/{}", source.basename);
            fs.createNewFile(&out).map_err(gatk)?;
            paths.clear();
            while let Some(chunk) = chunks.next_if(|c| c.file == file) {
                paths.push(chunk.path);
            }
            if paths.is_empty() {
                // A zero-byte file mixed with nonempty ones has no group in
                // the original mapping; iteration fails after createNewFile.
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            fs.concat(&out, &paths).map_err(gatk)?;
        }
        Ok(())
    }
}
