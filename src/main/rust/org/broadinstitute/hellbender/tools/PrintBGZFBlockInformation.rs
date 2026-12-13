//! PrintBGZFBlockInformation from the pinned GATK release.
#![allow(non_snake_case)]
use crate::reference_types::{exception_if, exists, text, Failure, HtsResult};
use jni::{
    objects::{JByteArray, JObject},
    JNIEnv,
};

struct BGZFBlockMetadata {
    blockOffset: i64,
    compressedSize: i32,
    uncompressedSize: i32,
}

// These three constants are inlined in the release's PrintBGZFBlockInformation bytecode.
const MAX_COMPRESSED_BLOCK_SIZE: i32 = 65_536;
const BLOCK_HEADER_LENGTH: i32 = 18;
const BLOCK_LENGTH_OFFSET: i32 = 16;

fn readBytes(
    env: &mut JNIEnv,
    stream: &JObject,
    buffer: &JByteArray,
    offset: i32,
    length: i32,
) -> HtsResult<i32> {
    let mut bytesRead = 0;
    while bytesRead < length {
        let count = env
            .call_method(
                stream,
                "read",
                "([BII)I",
                &[
                    buffer.into(),
                    (offset + bytesRead).into(),
                    (length - bytesRead).into(),
                ],
            )?
            .i()?;
        if count < 0 && bytesRead == 0 {
            return Ok(count);
        }
        if count <= 0 {
            break;
        }
        bytesRead += count;
    }
    Ok(bytesRead)
}
fn unpackInt16(env: &mut JNIEnv, buffer: &JByteArray, offset: i32) -> HtsResult<i32> {
    let mut bytes = [0i8; 2];
    env.get_byte_array_region(buffer, offset, &mut bytes)?;
    Ok(i32::from(u16::from_le_bytes(bytes.map(|b| b as u8))))
}
fn unpackInt32(env: &mut JNIEnv, buffer: &JByteArray, offset: i32) -> HtsResult<i32> {
    let mut bytes = [0i8; 4];
    env.get_byte_array_region(buffer, offset, &mut bytes)?;
    Ok(i32::from_le_bytes(bytes.map(|b| b as u8)))
}
fn malformed(message: String) -> Failure {
    Failure(2, format!("Couldn't read file. Error was: Error while parsing BGZF file. with exception: {message}"))
}
fn processNextBlock(
    env: &mut JNIEnv,
    stream: &JObject,
    streamSource: &str,
    streamOffset: &mut i64,
) -> HtsResult<Option<BGZFBlockMetadata>> {
    let buffer = env.new_byte_array(MAX_COMPRESSED_BLOCK_SIZE)?;
    let blockOffset = *streamOffset;
    let headerByteCount = readBytes(env, stream, &buffer, 0, BLOCK_HEADER_LENGTH)?;
    if headerByteCount <= 0 {
        return Ok(None);
    }
    if headerByteCount != BLOCK_HEADER_LENGTH {
        return Err(malformed(format!(
            "Incorrect header size for file: {streamSource}"
        )));
    }
    *streamOffset = streamOffset.wrapping_add(i64::from(headerByteCount));
    let blockLength = unpackInt16(env, &buffer, BLOCK_LENGTH_OFFSET)? + 1;
    if !(BLOCK_HEADER_LENGTH..=MAX_COMPRESSED_BLOCK_SIZE).contains(&blockLength) {
        return Err(malformed(format!(
            "Unexpected compressed block length: {blockLength} for {streamSource}"
        )));
    }
    let remaining = blockLength - BLOCK_HEADER_LENGTH;
    let dataByteCount = readBytes(env, stream, &buffer, BLOCK_HEADER_LENGTH, remaining)?;
    if dataByteCount != remaining {
        return Err(malformed(format!("Premature end of file: {streamSource}")));
    }
    *streamOffset = streamOffset.wrapping_add(i64::from(dataByteCount));
    let uncompressedSize = unpackInt32(env, &buffer, blockLength - 4)?;
    if uncompressedSize < 0 {
        return Err(malformed(format!(
            "{streamSource} has invalid uncompressed length: {uncompressedSize}"
        )));
    }
    Ok(Some(BGZFBlockMetadata {
        blockOffset,
        compressedSize: blockLength,
        uncompressedSize,
    }))
}

fn println(env: &mut JNIEnv, output: &JObject, value: &str) -> HtsResult<()> {
    let s = env.new_string(value)?;
    env.call_method(output, "println", "(Ljava/lang/String;)V", &[(&s).into()])?;
    Ok(())
}
fn printf(env: &mut JNIEnv, output: &JObject, format: &str, values: &[JObject]) -> HtsResult<()> {
    let args = env.new_object_array(values.len() as i32, "java/lang/Object", JObject::null())?;
    for (i, value) in values.iter().enumerate() {
        env.set_object_array_element(&args, i as i32, value)?;
    }
    let format = env.new_string(format)?;
    env.call_method(
        output,
        "printf",
        "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/io/PrintStream;",
        &[(&format).into(), (&args).into()],
    )?;
    Ok(())
}
fn integer<'j>(env: &mut JNIEnv<'j>, n: i32) -> HtsResult<JObject<'j>> {
    Ok(env
        .call_static_method(
            "java/lang/Integer",
            "valueOf",
            "(I)Ljava/lang/Integer;",
            &[n.into()],
        )?
        .l()?)
}
fn close(env: &mut JNIEnv, object: &JObject) -> HtsResult<()> {
    env.call_method(object, "close", "()V", &[])?;
    Ok(())
}

fn uri(env: &mut JNIEnv, path: &JObject) -> HtsResult<String> {
    let absolute = env
        .call_method(path, "toAbsolutePath", "()Ljava/nio/file/Path;", &[])?
        .l()?;
    let uri = env
        .call_method(absolute, "toUri", "()Ljava/net/URI;", &[])?
        .l()?;
    text(env, &uri, "toString")
}

struct PrintBGZFBlockInformation<'j> {
    bgzfPath: JObject<'j>,
    bgzfPathString: String,
    outStream: JObject<'j>,
    ownsOutput: bool,
    streamOffset: i64,
}
impl<'j> PrintBGZFBlockInformation<'j> {
    fn onStartup(
        env: &mut JNIEnv<'j>,
        input: Option<&str>,
        output: Option<&str>,
    ) -> HtsResult<Self> {
        let input = input.ok_or_else(|| {
            Failure(
                3,
                "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
            )
        })?;
        let bgzfPath = crate::io_utils::getPath(env, input)?;
        if !exists(env, &bgzfPath)? {
            return Err(Failure(2, format!("File {input} does not exist")));
        }
        let valid = env.call_static_method(
            "htsjdk/samtools/util/IOUtil",
            "isBlockCompressed",
            "(Ljava/nio/file/Path;)Z",
            &[(&bgzfPath).into()],
        );
        let message=match valid {
            Ok(value) => (!value.z()?).then_some("File is not a valid BGZF file. Could be a regular GZIP file, or some other non-BGZF format."),
            Err(error) => {
                if exception_if(env,"java/io/IOException")?.is_none() { return Err(error.into()); }
                Some("Unable to determine whether file is a valid BGZF file")
            }
        };
        if let Some(message) = message {
            return Err(Failure(
                2,
                format!(
                    "Couldn't read file {}. Error was: {message}",
                    uri(env, &bgzfPath)?
                ),
            ));
        }
        let outStream = if let Some(name) = output {
            let arg = env.new_string(name)?;
            match env.new_object(
                "java/io/PrintStream",
                "(Ljava/lang/String;)V",
                &[(&arg).into()],
            ) {
                Ok(out) => out,
                Err(error) => {
                    let Some(exception) = exception_if(env, "java/io/FileNotFoundException")?
                    else {
                        return Err(error.into());
                    };
                    let message = text(env, &exception, "getMessage")?;
                    return Err(Failure(2,format!("Couldn't write file {name} because Unable to open output file with exception {message}")));
                }
            }
        } else {
            env.get_static_field("java/lang/System", "out", "Ljava/io/PrintStream;")?
                .l()?
        };
        Ok(Self {
            bgzfPath,
            bgzfPathString: input.to_owned(),
            outStream,
            ownsOutput: output.is_some(),
            streamOffset: 0,
        })
    }
    fn readBlocks(
        &mut self,
        env: &mut JNIEnv,
        stream: &JObject,
        indices: &JObject,
    ) -> HtsResult<(i32, Option<BGZFBlockMetadata>)> {
        let name = env
            .call_method(&self.bgzfPath, "getFileName", "()Ljava/nio/file/Path;", &[])?
            .l()?;
        printf(
            env,
            &self.outStream,
            "BGZF block information for file: %s\n\n",
            &[name],
        )?;
        let mut blockNumber = 0i32;
        let mut previous: Option<BGZFBlockMetadata> = None;
        loop {
            let block =
                env.with_local_frame(32, |env| -> HtsResult<Option<BGZFBlockMetadata>> {
                    let Some(block) = processNextBlock(
                        env,
                        stream,
                        &self.bgzfPathString,
                        &mut self.streamOffset,
                    )?
                    else {
                        return Ok(None);
                    };
                    blockNumber = blockNumber.wrapping_add(1);
                    if previous.as_ref().is_some_and(|b| b.uncompressedSize == 0) {
                        let index = blockNumber.wrapping_sub(1);
                        let n = integer(env, index)?;
                        env.call_method(indices, "add", "(Ljava/lang/Object;)Z", &[(&n).into()])?;
                        println(
                            env,
                            &self.outStream,
                            "*******************************************************",
                        )?;
                        println(
                            env,
                            &self.outStream,
                            "ERROR: Premature BGZF 0-byte terminator block was found",
                        )?;
                        println(env, &self.outStream, &format!("at block number: {index}"))?;
                        println(
                            env,
                            &self.outStream,
                            "*******************************************************",
                        )?;
                        println(env, &self.outStream, "")?;
                    }
                    let n = integer(env, blockNumber)?;
                    let offset = env
                        .call_static_method(
                            "java/lang/Long",
                            "valueOf",
                            "(J)Ljava/lang/Long;",
                            &[block.blockOffset.into()],
                        )?
                        .l()?;
                    printf(
                        env,
                        &self.outStream,
                        "Block #%d at file offset %d\n",
                        &[n, offset],
                    )?;
                    let compressed = integer(env, block.compressedSize)?;
                    printf(
                        env,
                        &self.outStream,
                        "\t- compressed size: %d\n",
                        &[compressed],
                    )?;
                    let uncompressed = integer(env, block.uncompressedSize)?;
                    printf(
                        env,
                        &self.outStream,
                        "\t- uncompressed size: %d\n",
                        &[uncompressed],
                    )?;
                    println(env, &self.outStream, "")?;
                    Ok(Some(block))
                })?;
            match block {
                Some(block) => previous = Some(block),
                None => break,
            }
        }
        Ok((blockNumber, previous))
    }
    fn doWork(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let indices = env.new_object("java/util/ArrayList", "()V", &[])?;
        let options = env.new_object_array(0, "java/nio/file/OpenOption", JObject::null())?;
        let stream = env
            .call_static_method(
                "java/nio/file/Files",
                "newInputStream",
                "(Ljava/nio/file/Path;[Ljava/nio/file/OpenOption;)Ljava/io/InputStream;",
                &[(&self.bgzfPath).into(), (&options).into()],
            )?
            .l()?;
        let result = self.readBlocks(env, &stream, &indices);
        let primary = if env.exception_check()? {
            let e = env.exception_occurred()?;
            env.exception_clear()?;
            Some(e)
        } else {
            None
        };
        let closed = close(env, &stream);
        if let Some(e) = primary {
            if env.exception_check()? {
                let suppressed = env.exception_occurred()?;
                env.exception_clear()?;
                env.call_method(
                    &e,
                    "addSuppressed",
                    "(Ljava/lang/Throwable;)V",
                    &[(&suppressed).into()],
                )?;
            }
            env.throw(e)?;
        } else if result.is_err() && env.exception_check()? {
            // A Rust parse error remains the primary exception of the try-with-resources block.
            env.exception_clear()?;
        }
        let (number, last) = result?;
        closed?;
        if last.is_none_or(|b| b.uncompressedSize != 0) {
            println(
                env,
                &self.outStream,
                "******************************************************",
            )?;
            println(
                env,
                &self.outStream,
                "ERROR: Final BGZF 0-byte terminator block was MISSING!",
            )?;
            println(
                env,
                &self.outStream,
                "******************************************************",
            )?;
        } else {
            println(
                env,
                &self.outStream,
                "***************************************************************************",
            )?;
            println(
                env,
                &self.outStream,
                &format!(
                    "Final BGZF 0-byte terminator block FOUND as expected at block number {number}"
                ),
            )?;
            println(
                env,
                &self.outStream,
                "***************************************************************************",
            )?;
        }
        println(env, &self.outStream, "")?;
        if !env.call_method(&indices, "isEmpty", "()Z", &[])?.z()? {
            println(
                env,
                &self.outStream,
                "***********************************************************",
            )?;
            println(
                env,
                &self.outStream,
                "ERROR: Premature BGZF 0-byte terminator block(s) were found",
            )?;
            let comma = env.new_string(",")?;
            let joined = env
                .call_static_method(
                    "org/apache/commons/lang3/StringUtils",
                    "join",
                    "(Ljava/lang/Iterable;Ljava/lang/String;)Ljava/lang/String;",
                    &[(&indices).into(), (&comma).into()],
                )?
                .l()?;
            let numbers = text(env, &joined, "toString")?;
            println(
                env,
                &self.outStream,
                &format!("at block number(s): {numbers}"),
            )?;
            println(
                env,
                &self.outStream,
                "***********************************************************",
            )?;
            println(env, &self.outStream, "")?;
        }
        Ok(())
    }
    fn onShutdown(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        if self.ownsOutput {
            close(env, &self.outStream)?;
        }
        Ok(())
    }
}

pub(crate) fn execute(
    env: &mut JNIEnv,
    input: Option<&str>,
    output: Option<&str>,
) -> HtsResult<()> {
    let mut tool = None;
    let result = (|| -> HtsResult<()> {
        program::toolInfo(env, OWNER, "Initializing engine")?;
        let active = tool.insert(PrintBGZFBlockInformation::onStartup(env, input, output)?);
        program::toolInfo(env, OWNER, "Done initializing engine")?;
        let result = active.doWork(env);
        if result.is_err() {
            if let Some(exc) = exception_if(env, "java/io/IOException")? {
                return Err(malformed(text(env, &exc, "getMessage")?));
            }
        }
        result
    })()
    .map_err(|error| program::commandLineException(env, error));
    let shutdown = program::toolInfo(env, OWNER, "Shutting down engine")
        .and_then(|()| tool.map_or(Ok(()), |mut tool| tool.onShutdown(env)));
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
    println(env, &stream, msg)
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
        return system_line(env,"out","The Genome Analysis Toolkit (GATK) v4.7.0.0\nHTSJDK Version: 5.0.0\nPicard Version: 3.5.0");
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
            system_line(env, "err", "Version:4.7.0.0")?;
            return system_line(env, "out", "Tool returned:\n0");
        }
        Ok(program::ParsedArguments::Values(values, _)) => Options::parse(env, &config, values),
        Err(e) => Err(e),
    };
    let options = match options {
        Err(e @ Failure(1, _)) => {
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
    let edge = "!".repeat(60);
    let warning=format!("\n\n\x1b[1m\x1b[31m   {edge}\n\n   Warning: {TOOL} is an EXPERIMENTAL tool and should not be used for production\n\n   {edge}\x1b[0m\n\n");
    crate::logging_utils::log(env, OWNER, "warn", &warning)?;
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
    use std::process::ExitCode;
    let run = crate::read_runtime::with_command_jvm(|env, already_attached| {
        let thread = env
            .call_static_method(
                "java/lang/Thread",
                "currentThread",
                "()Ljava/lang/Thread;",
                &[],
            )?
            .l()?;
        let previous = env
            .call_method(
                &thread,
                "getContextClassLoader",
                "()Ljava/lang/ClassLoader;",
                &[],
            )?
            .l()?;
        if previous.is_null() && !already_attached {
            // JNI-attached native threads initially lack the application class loader installed by java.main.
            let loader = env
                .call_static_method(
                    "java/lang/ClassLoader",
                    "getSystemClassLoader",
                    "()Ljava/lang/ClassLoader;",
                    &[],
                )?
                .l()?;
            env.call_method(
                &thread,
                "setContextClassLoader",
                "(Ljava/lang/ClassLoader;)V",
                &[(&loader).into()],
            )?;
        }
        let result = program::platformArguments(env, args)
            .and_then(|raw| instanceMain(env, raw, already_attached))
            .map_err(|error| program::commandLineException(env, error));
        env.call_method(
            &thread,
            "setContextClassLoader",
            "(Ljava/lang/ClassLoader;)V",
            &[(&previous).into()],
        )?;
        match result {
            Ok(()) => Ok(ExitCode::SUCCESS),
            Err(Failure(code, message)) => {
                let msg = if matches!(code, 1 | 2) {
                    program::printDecoratedUserException(&message)
                } else {
                    message
                };
                program::printErrorLine(env, &msg)?;
                Ok(ExitCode::from(code))
            }
        }
    });
    match run {
        Ok(code) => code,
        Err(Failure(code, msg)) => {
            eprintln!("{msg}");
            ExitCode::from(code)
        }
    }
}
