//! ParallelCopyGCSDirectoryIntoHDFSSpark, with provider-specific GCS and
//! HDFS operations supplied by the runtime. No fallback to local paths.
#![allow(non_snake_case)]

use crate::{
    bucket_utils_native::{isGcsUrl, isHadoopUrl},
    command_line_program_native::{self as command, infoEnabled, warnEnabled},
    failure::{Failure, HtsResult},
    gatk_spark_tool::GATKSparkTool,
    main_program::ToolUsage,
    read_walker_native,
    spark_command_line_program::SparkCommandLineProgram,
    variant_walker::native::{report, user},
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};
use std::{
    ffi::OsStr,
    io::{self, Read, Write},
    process::ExitCode,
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
    Failure(
        3,
        format!("org.broadinstitute.hellbender.exceptions.GATKException: {error}"),
    )
}

impl<'a> ParallelCopyGCSDirectoryIntoHDFSSpark<'a> {
    pub fn new(input: &'a str, output: &'a str) -> Self {
        Self {
            inputGCSPath: input,
            inputGlob: INPUT_GLOB_ALL_FILES,
            outputHDFSDirectory: output,
        }
    }

    fn checkPaths(input: Option<&'a str>, output: Option<&'a str>) -> HtsResult<Self> {
        let input = input.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        if !isGcsUrl(input) {
            return Err(user(format!("Input path {input} is not a GCS URI")));
        }
        let output = output.ok_or_else(|| Failure(3,
            "java.lang.NullPointerException: Cannot invoke \"String.startsWith(String)\" because \"path\" is null".into()))?;
        if !isHadoopUrl(output) {
            return Err(user(format!(
                "Output directory {output} is not an HDFS URI"
            )));
        }
        Ok(Self::new(input, output))
    }

    pub fn runTool<G: CloudStorage, H: HadoopFileSystem>(
        &self,
        gcs: &G,
        fs: &H,
        workers: usize,
    ) -> HtsResult<()> {
        Self::checkPaths(Some(self.inputGCSPath), Some(self.outputHDFSDirectory))?;
        self.copy(gcs, fs, workers)
    }

    fn copy<G: CloudStorage, H: HadoopFileSystem>(
        &self,
        gcs: &G,
        fs: &H,
        workers: usize,
    ) -> HtsResult<()> {
        let result = self.transfer(gcs, fs, workers);
        let close = fs.close().map_err(gatk);
        result.and(close)
    }

    fn transfer<G: CloudStorage, H: HadoopFileSystem>(
        &self,
        gcs: &G,
        fs: &H,
        workers: usize,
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
        if chunks.is_empty() {
            if infoEnabled() {
                eprintln!("INFO  {TOOL} - no files found to copy");
            }
            return Ok(());
        }

        // Keep at most one active stream pair per worker. The chunk plan
        // already has numeric order, so completion order never determines
        // the order passed to HDFS concat.
        let index = AtomicUsize::new(0);
        let stop = AtomicBool::new(false);
        thread::scope(|scope| -> HtsResult<()> {
            let mut tasks = Vec::new();
            for _ in 0..workers.max(1).min(chunks.len()) {
                tasks.push(scope.spawn(|| -> HtsResult<()> {
                    let mut buffer = Vec::new();
                    while !stop.load(Ordering::Relaxed) {
                        let Some(chunk) = chunks.get(index.fetch_add(1, Ordering::Relaxed)) else {
                            break;
                        };
                        let file = &files[chunk.file];
                        if let Err(e) = Self::readChunkToHdfs(
                            gcs,
                            fs,
                            &file.uri,
                            block,
                            chunk.number,
                            &chunk.path,
                            &mut buffer,
                        ) {
                            stop.store(true, Ordering::Relaxed);
                            return Err(gatk(format!("{e}; inputGCSPathFinal = {}", file.uri)));
                        }
                    }
                    Ok(())
                }));
            }
            let mut result = Ok(());
            for task in tasks {
                let outcome = task
                    .join()
                    .unwrap_or_else(|_| Err(gatk("Copy worker failed")));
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
            } else {
                gatk(e)
            }
        };
        let path = gcs.stat(input).map_err(failure)?;
        if path.directory {
            if infoEnabled() {
                eprintln!("INFO  {TOOL} - transferring input directory: {input}");
            }
            gcs.directoryStream(input, self.inputGlob).map_err(failure)
        } else {
            if infoEnabled() {
                eprintln!("INFO  {TOOL} - transferring single file: {input}");
            }
            if self.inputGlob != INPUT_GLOB_ALL_FILES && warnEnabled() {
                eprintln!("WARN  ParallelCopyGCSDirectoryIntoHDFSSpark - Input glob {} specified, but input argument was not a directory. Ignoring glob.", self.inputGlob);
            }
            Ok(vec![path])
        }
    }

    pub fn getChunkSize(fs: &impl HadoopFileSystem) -> HtsResult<u64> {
        let raw = fs.blockSize().map_err(gatk)?;
        let n = raw.parse::<i64>().map_err(|_| {
            Failure(
                3,
                format!("java.lang.NumberFormatException: For input string: \"{raw}\""),
            )
        })?;
        u64::try_from(n).map_err(|_| Failure(69, "Negative HDFS block size".into()))
    }

    fn setupChunks(dir: &str, block: u64, files: &[ObjectPath]) -> HtsResult<Vec<Chunk>> {
        let mut chunks = Vec::new();
        for (file, source) in files.iter().enumerate() {
            if source.directory {
                if infoEnabled() {
                    eprintln!("INFO  {TOOL} - skipping directory {}", source.uri);
                }
                continue;
            }
            if source.basename.is_empty()
                || source.basename.contains('/')
                || matches!(source.basename.as_str(), "." | "..")
            {
                return Err(Failure(69, "Invalid object basename".into()));
            }
            if block == 0 {
                return Err(Failure(
                    3,
                    "java.lang.ArithmeticException: / by zero".into(),
                ));
            }
            let count = source.size.div_ceil(block);
            if count > i32::MAX as u64 || source.size > i64::MAX as u64 {
                return Err(Failure(
                    69,
                    "GCS object exceeds Spark partition limits".into(),
                ));
            }
            if infoEnabled() {
                eprintln!(
                    "INFO  {TOOL} - processing path {}, size = {}, chunks = {count}",
                    source.uri, source.size
                );
            }
            for number in 0..count as usize {
                let path = format!("{dir}/{}.chunk.{number}", source.basename);
                chunks.push(Chunk { file, number, path });
            }
        }
        Ok(chunks)
    }

    /// Copy one numeric chunk. The caller owns the reusable worker buffer.
    /// The last read can end before the requested block size.
    pub fn readChunkToHdfs<G: CloudStorage, H: HadoopFileSystem>(
        gcs: &G,
        fs: &H,
        inputGCSPathFinal: &str,
        chunkSize: u64,
        chunkNum: usize,
        chunkPath: &str,
        buffer: &mut Vec<u8>,
    ) -> io::Result<()> {
        let start = chunkSize
            .checked_mul(chunkNum as u64)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "Chunk offset overflow"))?;
        let mut source = gcs.openRange(inputGCSPathFinal, start, chunkSize)?;
        let mut output = fs.createFile(chunkPath)?;
        let copy = (|| -> io::Result<()> {
            buffer.resize(chunkSize.min(SIXTY_FOUR_MIB as u64) as usize, 0);
            let mut remaining = chunkSize;
            while remaining > 0 {
                let n = remaining.min(buffer.len() as u64) as usize;
                let read = source.read(&mut buffer[..n])?;
                if read == 0 {
                    break;
                }
                output.write_all(&buffer[..read])?;
                remaining -= read as u64;
            }
            output.flush()
        })();
        copy.and(fs.finish(output))
    }

    fn concatenateChunks(
        dir: &str,
        fs: &impl HadoopFileSystem,
        files: &[ObjectPath],
        chunks: Vec<Chunk>,
    ) -> HtsResult<()> {
        let mut chunks = chunks.into_iter().peekable();
        let mut paths = Vec::new();
        for (file, source) in files.iter().enumerate() {
            if source.directory {
                continue;
            }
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

const TOOL: &str = "ParallelCopyGCSDirectoryIntoHDFSSpark";
const USAGE: ToolUsage = ToolUsage::ParallelCopyGCSDirectoryIntoHDFSSpark;

fn arguments() -> Vec<Spec<'static>> {
    let mut fields = vec![
        Spec::new(INPUT_GCS_PATH_LONG_NAME, "", false, false),
        Spec::new(INPUT_GLOB, "", false, false),
        Spec::new(OUTPUT_HDFS_DIRECTORY_LONG_NAME, "", false, false),
        Spec::new("create-output-variant-index", "OVI", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new(
            crate::config_factory_native::GATK_CONFIG_FILE_OPTION,
            "",
            false,
            false,
        ),
        Spec::new(
            crate::spark_command_line_program::SPARK_PROGRAM_NAME_LONG_NAME,
            "",
            false,
            false,
        ),
        Spec::new("bam-partition-size", "", false, false),
        Spec::new("use-nio", "", true, false),
    ];
    // GATKSparkTool has optional reference and reads inputs. Neither is
    // the object to copy, and the standard -O is not a destination alias.
    for mut spec in read_walker_native::ARGS.iter().copied() {
        match spec.name {
            "output" | "disable-bam-index-caching" | "add-output-sam-program-record" => continue,
            "input" | "read-index" | "reference" | "tmp-dir" => spec = spec.taggable(),
            _ => {}
        }
        spec.required = false;
        fields.push(spec);
    }
    fields.extend(crate::reads_spark_sink::ARGUMENTS);
    fields.extend_from_slice(crate::spark_command_line_argument_collection::ARGUMENTS);
    fields.extend(
        read_walker_native::library::ARGUMENTS
            .iter()
            .map(|(spec, _)| *spec),
    );
    fields
}

fn bind(args: &ParsedArguments<'_>) -> HtsResult<Option<i32>> {
    let retries = command::bindFileArguments(args, &[])?;
    crate::required_interval_argument_collection::ReadIntervalOptions::bind(args)?;
    crate::gatk_spark_tool::bamPartitionSplitSize(args)?;
    crate::reads_spark_sink::validateArguments(args)?;
    Ok(retries)
}

fn execute(
    argv: &[impl AsRef<OsStr>],
    copy: impl FnOnce(&ParallelCopyGCSDirectoryIntoHDFSSpark<'_>, usize) -> HtsResult<()>,
) -> HtsResult<()> {
    crate::queryname_sam::run_with_usage(
        argv,
        &arguments(),
        crate::gkl_bgzf::Level::Launcher,
        Some(USAGE),
        |args| {
            let retries = bind(args).inspect_err(|_| USAGE.print_parse_error_usage())?;
            for name in [INPUT_GCS_PATH_LONG_NAME, OUTPUT_HDFS_DIRECTORY_LONG_NAME] {
                if !args.has(name) {
                    let error = Failure(
                        1,
                        format!("Argument {name} was missing: Argument '{name}' is required"),
                    );
                    USAGE.print_read_interval_error_usage(args, &error);
                    return Err(error);
                }
            }
            if args.get("verbosity") == Some("null") {
                return Err(Failure(3, "java.lang.NullPointerException".into()));
            }
            Ok(retries)
        },
        |args, _, retries| {
            command::withVerbosity(args.get("verbosity"), || {
                if retries.is_some_and(|value| value < 0) {
                    return Err(Failure(
                        3,
                        "java.lang.IllegalArgumentException: maxRetries must be >= 0".into(),
                    ));
                }
                if warnEnabled() {
                    crate::tool_status::warnOnToolStatus(
                        TOOL,
                        crate::tool_status::ToolStatus::Beta,
                    );
                }
                SparkCommandLineProgram::new(TOOL, args)
                    .doWork(args, |context| {
                        let _inputs = GATKSparkTool::initializeInputs(
                            context,
                            args,
                            &["WellformedReadFilter"],
                        )?;
                        let mut tool = ParallelCopyGCSDirectoryIntoHDFSSpark::checkPaths(
                            args.get(INPUT_GCS_PATH_LONG_NAME).filter(|&v| v != "null"),
                            args.get(OUTPUT_HDFS_DIRECTORY_LONG_NAME)
                                .filter(|&v| v != "null"),
                        )?;
                        if let Some(glob) = args.get(INPUT_GLOB) {
                            if glob == "null" {
                                return Err(Failure(
                                    69,
                                    "A null GCS file glob is unsupported".into(),
                                ));
                            }
                            tool.inputGlob = glob;
                        }
                        copy(&tool, context.workers)
                    })
                    .inspect_err(|error| USAGE.print_read_interval_error_usage(args, error))
            })
        },
    )
}

/// Execute the native CLI against caller-provided storage implementations.
/// The destination filesystem is closed after transfer, including on errors.
pub fn run_with_filesystems(
    argv: &[impl AsRef<OsStr>],
    gcs: &impl CloudStorage,
    fs: &impl HadoopFileSystem,
) -> HtsResult<()> {
    execute(argv, |tool, workers| tool.copy(gcs, fs, workers))
}

pub(crate) fn run_os(argv: &[impl AsRef<OsStr>]) -> ExitCode {
    report(execute(argv, |_, _| {
        Err(Failure(
            69,
            "Native GCS and HDFS providers are required for this transfer".into(),
        ))
    }))
}
