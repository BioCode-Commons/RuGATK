//! PrintBGZFBlockInformation from the pinned GATK release.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::{BlockCompressedStreamConstants as BGZF, IOUtil},
};
use std::{
    fs::File,
    io::{self, BufReader, BufWriter, Read, Write},
    path::PathBuf,
};

struct BGZFBlockMetadata {
    blockOffset: i64,
    compressedSize: i32,
    uncompressedSize: i32,
}

fn malformed(message: impl std::fmt::Display) -> Failure {
    Failure(2, format!("Couldn't read file. Error was: Error while parsing BGZF file. with exception: {message}"))
}

fn readBytes(stream: &mut impl Read, mut buffer: &mut [u8]) -> HtsResult<usize> {
    let len = buffer.len();
    while !buffer.is_empty() {
        match stream.read(buffer) {
            Ok(0) => break,
            Ok(n) => buffer = &mut buffer[n..],
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(malformed(e)),
        }
    }
    Ok(len - buffer.len())
}

fn unpackInt16(buffer: &[u8], offset: usize) -> usize {
    usize::from(u16::from_le_bytes([buffer[offset], buffer[offset + 1]]))
}

fn unpackInt32(buffer: &[u8], offset: usize) -> i32 {
    i32::from_le_bytes([
        buffer[offset],
        buffer[offset + 1],
        buffer[offset + 2],
        buffer[offset + 3],
    ])
}

struct PrintBGZFBlockInformation<'a> {
    bgzfPath: PathBuf,
    bgzfPathString: &'a str,
    streamOffset: i64,
    outStream: BufWriter<Box<dyn Write>>,
}

impl<'a> PrintBGZFBlockInformation<'a> {
    fn onStartup(input: Option<&'a str>, output: Option<&str>) -> HtsResult<Self> {
        let input = input.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        let feature = HtsPath::new(input).map_err(|e| Failure(2, e.to_string()))?;
        let path = feature.toPath().map_err(|e| Failure(2, e.to_string()))?;
        if !path.exists() {
            return Err(Failure(2, format!("File {input} does not exist")));
        }
        let message=match IOUtil::isBlockCompressed(path) {
            Ok(true)=>None,
            Ok(false)=>Some("File is not a valid BGZF file. Could be a regular GZIP file, or some other non-BGZF format."),
            Err(_)=>Some("Unable to determine whether file is a valid BGZF file"),
        };
        if let Some(message) = message {
            let uri = feature.getURIString();
            let slash = if path.is_dir() && !uri.ends_with('/') {
                "/"
            } else {
                ""
            };
            return Err(Failure(
                2,
                format!("Couldn't read file {uri}{slash}. Error was: {message}"),
            ));
        }
        let out: Box<dyn Write> = if let Some(name) = output {
            Box::new(File::create(name).map_err(|e|{
                let error=e.to_string();
                let reason=error.split(" (os error ").next().unwrap_or(&error);
                Failure(2,format!("Couldn't write file {name} because Unable to open output file with exception {name} ({reason})"))
            })?)
        } else {
            Box::new(io::stdout())
        };
        Ok(Self {
            bgzfPath: path.to_owned(),
            bgzfPathString: input,
            streamOffset: 0,
            outStream: BufWriter::with_capacity(65536, out),
        })
    }

    fn processNextBlock(
        &mut self,
        stream: &mut impl Read,
        buffer: &mut [u8],
    ) -> HtsResult<Option<BGZFBlockMetadata>> {
        let streamSource = self.bgzfPathString;
        let blockAddress = self.streamOffset;
        let headerByteCount = readBytes(stream, &mut buffer[..BGZF::BLOCK_HEADER_LENGTH])?;
        if headerByteCount == 0 {
            return Ok(None);
        }
        if headerByteCount != BGZF::BLOCK_HEADER_LENGTH {
            return Err(malformed(format!(
                "Incorrect header size for file: {streamSource}"
            )));
        }
        self.streamOffset = self.streamOffset.wrapping_add(headerByteCount as i64);
        let blockLength = unpackInt16(buffer, BGZF::BLOCK_LENGTH_OFFSET) + 1;
        if !(BGZF::BLOCK_HEADER_LENGTH..=buffer.len()).contains(&blockLength) {
            return Err(malformed(format!(
                "Unexpected compressed block length: {blockLength} for {streamSource}"
            )));
        }
        let remaining = blockLength - BGZF::BLOCK_HEADER_LENGTH;
        let dataByteCount = readBytes(stream, &mut buffer[BGZF::BLOCK_HEADER_LENGTH..blockLength])?;
        if dataByteCount != remaining {
            return Err(malformed(format!("Premature end of file: {streamSource}")));
        }
        self.streamOffset = self.streamOffset.wrapping_add(dataByteCount as i64);
        let uncompressedLength = unpackInt32(buffer, blockLength - 4);
        if uncompressedLength < 0 {
            return Err(malformed(format!(
                "{streamSource} has invalid uncompressed length: {uncompressedLength}"
            )));
        }
        Ok(Some(BGZFBlockMetadata {
            blockOffset: blockAddress,
            compressedSize: blockLength as i32,
            uncompressedSize: uncompressedLength,
        }))
    }

    fn doWork(&mut self) -> HtsResult<()> {
        let file = File::open(&self.bgzfPath).map_err(malformed)?;
        let mut stream = BufReader::with_capacity(128 * 1024, file);
        // Only bytes fully read in this iteration are inspected.
        let mut buffer = vec![0; BGZF::MAX_COMPRESSED_BLOCK_SIZE];
        let mut blockNumber = 0i32;
        let mut previousWasTerminator = false;
        let mut nonFinalTerminatorBlockIndices = Vec::new();
        // PrintStream retains output errors internally. This tool never calls checkError().
        let name = self
            .bgzfPath
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        let _ = writeln!(self.outStream, "BGZF block information for file: {name}\n");
        while let Some(info) = self.processNextBlock(&mut stream, &mut buffer)? {
            if previousWasTerminator {
                nonFinalTerminatorBlockIndices.push(blockNumber.to_string());
                let _=writeln!(self.outStream,"*******************************************************\nERROR: Premature BGZF 0-byte terminator block was found\nat block number: {blockNumber}\n*******************************************************\n");
            }
            blockNumber = blockNumber.wrapping_add(1);
            let _=writeln!(self.outStream,"Block #{blockNumber} at file offset {}\n\t- compressed size: {}\n\t- uncompressed size: {}\n",info.blockOffset,info.compressedSize,info.uncompressedSize);
            previousWasTerminator = info.uncompressedSize == 0;
        }
        if previousWasTerminator {
            let _=writeln!(self.outStream,"***************************************************************************\nFinal BGZF 0-byte terminator block FOUND as expected at block number {blockNumber}\n***************************************************************************\n");
        } else {
            let _=writeln!(self.outStream,"******************************************************\nERROR: Final BGZF 0-byte terminator block was MISSING!\n******************************************************\n");
        }
        if !nonFinalTerminatorBlockIndices.is_empty() {
            let _=writeln!(self.outStream,"***********************************************************\nERROR: Premature BGZF 0-byte terminator block(s) were found\nat block number(s): {}\n***********************************************************\n",nonFinalTerminatorBlockIndices.join(","));
        }
        Ok(())
    }

    fn onShutdown(&mut self) {
        let _ = self.outStream.flush();
    }
}

#[cfg(feature = "jvm-free")]
pub fn run_native_os(args: &[impl AsRef<std::ffi::OsStr>]) -> std::process::ExitCode {
    use crate::variant_walker::native::{arguments, report};
    report((|| {
        let (mut input, mut output) = (None, None);
        let intervals = arguments(args, |name, value| {
            let (slot, option) = match name {
                "bgzf-file" => (&mut input, "bgzf-file"),
                "O" | "output" => (&mut output, "O/output"),
                _ => {
                    let prefix = if name.len() == 1 { "-" } else { "" };
                    return Err(format!("{prefix}{name} is not a recognized option").into());
                }
            };
            if slot.replace(value).is_some() {
                return Err(format!("Illegal argument value: Argument '{option}' cannot be specified more than once.").into());
            }
            Ok(())
        })?;
        if !intervals.is_empty() {
            return Err("-L is not a recognized option".into());
        }
        let input =
            input.ok_or("Argument bgzf-file was missing: Argument 'bgzf-file' is required")?;
        let mut tool = PrintBGZFBlockInformation::onStartup(
            (input != "null").then_some(input),
            output.filter(|v| *v != "null"),
        )?;
        let result = tool.doWork();
        tool.onShutdown();
        result?;
        let _ = writeln!(io::stdout(), "Tool returned:\n0");
        Ok(())
    })())
}

#[cfg(feature = "htsjdk-jni")]
pub use launcher::run_os;
#[cfg(feature = "htsjdk-jni")]
mod launcher {
    use super::*;
    use crate::reference_types::exception_if;
    use jni::JNIEnv;

    fn execute(env: &mut JNIEnv, input: Option<&str>, output: Option<&str>) -> HtsResult<()> {
        let mut tool = None;
        let result = (|| -> HtsResult<()> {
            program::toolInfo(env, OWNER, "Initializing engine")?;
            let active = tool.insert(PrintBGZFBlockInformation::onStartup(input, output)?);
            program::toolInfo(env, OWNER, "Done initializing engine")?;
            active.doWork()
        })()
        .map_err(|error| program::commandLineException(env, error));
        let shutdown = program::toolInfo(env, OWNER, "Shutting down engine");
        if let Some(mut it) = tool {
            it.onShutdown();
        }
        result.and(shutdown)
    }
    const TOOL: &str = "PrintBGZFBlockInformation";
    const OWNER: &str = "org.broadinstitute.hellbender.tools.PrintBGZFBlockInformation";
    const SUMMARY: &str = "Print information about the compressed blocks in a BGZF format file";
    use crate::command_line_program::{self as program, Argument, Cardinality};

    const FIELDS: &[Argument] = &[
    Argument {
        name: "bgzf-file",
        short: "",
        kind: "String",
        doc: "The BGZF-format file for which to print block information",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "output",
        short: "O",
        kind: "String",
        doc:
            "File to which to write block information (if not specified, prints to standard output)",
        cardinality: Cardinality::Optional,
    },
    program::GATK_CONFIG_FILE,
    program::VERBOSITY,
    program::NIO_PROJECT_FOR_REQUESTER_PAYS,
    program::NIO_MAX_REOPENS,
    program::QUIET,
    program::tmpDir,
    program::useJdkDeflater,
    program::useJdkInflater,
];
    struct Options {
        input: Option<String>,
        output: Option<String>,
        quiet: bool,
        tmp_dir: Option<String>,
        retries: i32,
        payer: Option<String>,
        verbosity: Option<String>,
        jdk_deflater: bool,
        jdk_inflater: bool,
    }
    impl Options {
        fn parse(
            env: &mut JNIEnv,
            config: &crate::gatk_config::GATKConfig,
            values: Vec<(&Argument, Vec<String>)>,
        ) -> HtsResult<Self> {
            let mut options = Self {
                input: None,
                output: None,
                quiet: false,
                tmp_dir: None,
                retries: config.gcsMaxRetries(),
                payer: Some(config.gcsProjectForRequesterPays().to_owned()),
                verbosity: Some("INFO".into()),
                jdk_deflater: false,
                jdk_inflater: false,
            };
            let mut input = None;
            for (field, values) in values {
                program::validateGATKPaths(env, field, &values)?;
                let val = values.into_iter().next();
                let flag = val.as_ref().is_some_and(|v| v.eq_ignore_ascii_case("true"));
                match field.name {
                    "bgzf-file" => input = Some(val),
                    "output" => options.output = val,
                    "QUIET" => options.quiet = flag,
                    "tmp-dir" => options.tmp_dir = val,
                    "use-jdk-inflater" => options.jdk_inflater = flag,
                    "use-jdk-deflater" => options.jdk_deflater = flag,
                    "verbosity" => {
                        options.verbosity = program::verbosityValue(env, field, val.as_deref())?
                    }
                    "gcs-max-retries" => {
                        options.retries = program::integerValue(env, field, val.as_deref())?
                    }
                    "gcs-project-for-requester-pays" => options.payer = val,
                    _ => {}
                }
            }
            options.input = input.ok_or_else(|| {
                Failure(
                    1,
                    "Argument bgzf-file was missing: Argument 'bgzf-file' is required".into(),
                )
            })?;
            Ok(options)
        }
    }

    fn system_line(env: &mut JNIEnv, field: &str, msg: &str) -> HtsResult<()> {
        let stream = env
            .get_static_field("java/lang/System", field, "Ljava/io/PrintStream;")?
            .l()?;
        let text = env.new_string(msg)?;
        env.call_method(
            &stream,
            "println",
            "(Ljava/lang/String;)V",
            &[(&text).into()],
        )?;
        Ok(())
    }
    fn usage(env: &mut JNIEnv, config: &crate::gatk_config::GATKConfig) -> HtsResult<String> {
        let text = program::getUsage(env, TOOL, SUMMARY, config, FIELDS, None)?;
        Ok(format!(
            "\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n{text}"
        ))
    }
    fn instanceMain(env: &mut JNIEnv, raw: Vec<String>, embedded: bool) -> HtsResult<()> {
        let config = crate::config_factory::initializeConfigurationsFromCommandLineArgs(env, &raw)?;
        let visible = !embedded || crate::main_program::discoverProgramPackage(env)?;
        if raw
            .iter()
            .any(|v| matches!(v.as_str(), "-version" | "--version"))
        {
            return crate::main_program::print_version_to_system_out(env);
        }
        if !visible {
            return crate::main_program::unknownCommandInEmptyPackage(env, TOOL);
        }
        crate::logging_utils::initialize(env)?;
        let options = match program::parseDecodedArgs(env, FIELDS, raw) {
            Ok(program::ParsedArguments::Help) => {
                let help = usage(env, &config)?;
                let err = env
                    .get_static_field("java/lang/System", "err", "Ljava/io/PrintStream;")?
                    .l()?;
                let text = env.new_string(help)?;
                env.call_method(err, "print", "(Ljava/lang/String;)V", &[(&text).into()])?;
                return system_line(env, "out", "Tool returned:\n0");
            }
            Ok(program::ParsedArguments::Version) => {
                let version = crate::runtime_utils::getVersion(env)?;
                system_line(env, "err", &format!("Version:{version}"))?;
                return system_line(env, "out", "Tool returned:\n0");
            }
            Ok(program::ParsedArguments::Values(values, _)) => Options::parse(env, &config, values),
            Err(e) => Err(e),
        };
        let options = match options {
            Err(e @ crate::reference_types::DetailedFailure(1, _, _)) => {
                let help = usage(env, &config)?;
                system_line(env, "err", &help)?;
                return Err(e);
            }
            other => other?,
        };
        let start = program::now(env)?;
        let level = options.verbosity.as_deref().unwrap_or("");
        crate::logging_utils::setLoggingLevel(env, level)?;
        program::instanceMainPostParseArgs(
            env,
            OWNER,
            options.tmp_dir.as_deref(),
            options.jdk_deflater,
            options.jdk_inflater,
        )?;
        crate::bucket_utils::setGlobalNIODefaultOptions(
            env,
            options.retries,
            options.payer.as_deref(),
        )?;
        if !options.quiet {
            if let Err(e) = program::printStartupMessage(
                env,
                OWNER,
                &start,
                options.retries,
                options.payer.as_deref(),
                level,
                &config,
            ) {
                if exception_if(env, "java/lang/Exception")?.is_none() {
                    return Err(e);
                }
            }
        }
        program::warnOnToolStatus(env, OWNER, TOOL, program::ToolStatus::Experimental)?;
        let result = execute(env, options.input.as_deref(), options.output.as_deref())
            .map_err(|error| program::commandLineException(env, error));
        let done = if options.quiet {
            Ok(())
        } else {
            program::printCompletion(env, OWNER, &start)
        };
        result.and(done)?;
        system_line(env, "out", "Tool returned:\n0")
    }
    pub fn run_os(args: &[std::ffi::OsString]) -> std::process::ExitCode {
        program::run_native_command(args, instanceMain)
    }
}
