//! Assemble decoded htsget blocks in response order.
#![allow(non_snake_case)]

use crate::{
    failure::{Failure, HtsResult},
    htsget_error_response::HtsgetErrorResponse,
    htsget_request_builder::HtsgetRequestBuilder,
    htsget_response::HtsgetResponse,
    http_utils::{CloseableHttpClient, HttpUtils},
};
use ruhtsjdk::htsjdk::samtools::util::{nio::DeleteOnExitPathHook, Md5CalculatingInputStream};
use std::{
    fs::File,
    io::{self, Write},
    num::NonZeroUsize,
    path::{Path, PathBuf},
    sync::{mpsc, Arc},
    thread,
};

pub const URL_LONG_NAME: &str = "url";
pub const ID_LONG_NAME: &str = "id";
pub const FORMAT_LONG_NAME: &str = "format";
pub const CLASS_LONG_NAME: &str = "class";
pub const FIELDS_LONG_NAME: &str = "field";
pub const TAGS_LONG_NAME: &str = "tag";
pub const NOTAGS_LONG_NAME: &str = "notag";
pub const NUM_THREADS_LONG_NAME: &str = "reader-threads";
pub const CHECK_MD5_LONG_NAME: &str = "check-md5";

pub struct HtsgetReader {
    outputFile: Option<PathBuf>,
    tempDir: Option<PathBuf>,
    readerThreads: NonZeroUsize,
    checkMd5: bool,
}

fn user(message: impl Into<String>) -> Failure {
    Failure(2, message.into())
}

fn info(message: std::fmt::Arguments<'_>) {
    use std::time::{SystemTime, UNIX_EPOCH};
    if !crate::command_line_program_native::infoEnabled() {
        return;
    }
    let now = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default();
    let seconds = now.as_secs() as i64;
    let offset = rupicard_jdk::java::util::date::local_offset_seconds(seconds);
    let local = (seconds + i64::from(offset)).rem_euclid(86_400);
    let _ = writeln!(
        io::stderr().lock(),
        "{:02}:{:02}:{:02}.{:03} INFO  HtsgetReader - {message}",
        local / 3600, local / 60 % 60, local % 60, now.subsec_millis(),
    );
}

fn nullResponse() -> Failure {
    Failure(3, concat!(
        "java.lang.NullPointerException: Cannot invoke ",
        "\"org.broadinstitute.hellbender.tools.htsgetreader.HtsgetResponse.getBlocks()\" ",
        "because \"response\" is null",
    ).into())
}

impl HtsgetReader {
    pub fn new(
        outputFile: impl Into<PathBuf>,
        readerThreads: NonZeroUsize,
        checkMd5: bool,
    ) -> Self {
        Self {
            outputFile: Some(outputFile.into()),
            tempDir: None,
            readerThreads,
            checkMd5,
        }
    }

    // The pool, like Executors.newFixedThreadPool, starts workers only when
    // blocks are submitted. Scoped workers are joined in getDataParallel.
    fn onStartup(&self) -> &'static CloseableHttpClient {
        if self.readerThreads.get() > 1 {
            info(format_args!("Initializing with {} threads", self.readerThreads));
        }
        HttpUtils::getClient()
    }

    // Explicit null reaches FileOutputStream only after the ticket is parsed.
    fn output(&self) -> HtsResult<&Path> {
        self.outputFile.as_deref().ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))
    }

    fn getData(
        &self,
        response: Option<&HtsgetResponse>,
        cleanup: &Arc<DeleteOnExitPathHook>,
    ) -> HtsResult<()> {
        // The serial path opens the output before retrieving the block list.
        let path = self.output()?;
        let create = |_| {
            user(format!(
                "Could not create output file: {}",
                path.display()
            ))
        };
        let mut output = File::create(path).map_err(create)?;
        for block in response.ok_or_else(nullResponse)?.getBlocks()? {
            let block = block
                .as_ref()
                .ok_or_else(|| Failure(3, "java.lang.NullPointerException".into()))?;
            let mut input = block.getDataIn(Some(cleanup), None, self.tempDir.as_deref())?;
            io::copy(&mut input, &mut output)
                .map_err(|_| user("Failed to copy data block to output file"))?;
        }
        output.flush().map_err(create)
    }

    fn getDataParallel(
        &self,
        response: &HtsgetResponse,
        cleanup: &Arc<DeleteOnExitPathHook>,
    ) -> HtsResult<()> {
        let blocks = response.getBlocks()?;
        // In Java each b::getData is bound before FileOutputStream is opened.
        if blocks.iter().any(Option::is_none) {
            return Err(Failure(3, "java.lang.NullPointerException".into()));
        }
        let workers = self.readerThreads.get().min(blocks.len());
        let tempDir = self.tempDir.as_deref();
        let cancelled = std::sync::atomic::AtomicBool::new(false);
        let requests = crate::http_utils::CloseableHttpClient::queue(
            blocks
                .iter()
                .map(|block| block.as_ref().and_then(|b| b.getUri())),
            &cancelled,
        );
        thread::scope(|scope| {
            let requests = &requests;
            // Each worker owns every nth block. A bounded queue per worker
            // limits decoded data retained while an earlier block is pending.
            let mut streams = Vec::with_capacity(workers);
            let result = (|| {
                for index in 0..workers {
                    let (send, receive) = mpsc::sync_channel(1);
                    streams.push(receive);
                    thread::Builder::new()
                        .name(format!("htsgetReader-thread-{index}"))
                        .spawn_scoped(scope, move || {
                            for (block, pending) in blocks[index..]
                                .iter()
                                .zip(&requests[index..])
                                .step_by(workers)
                            {
                                let block = block.as_ref().expect("checked before submission");
                                if send
                                    .send(block.getDataIn(Some(cleanup), pending.as_ref(), tempDir))
                                    .is_err()
                                {
                                    break;
                                }
                            }
                        })
                        .map_err(|e| Failure(3, e.to_string()))?;
                }
                let create = |_| user("Could not create output file");
                let mut output = File::create(self.output()?).map_err(create)?;
                for index in 0..blocks.len() {
                    let mut input = match streams[index % workers].recv() {
                        Ok(Ok(stream)) => stream,
                        Ok(Err(e)) if e.0 == 69 => return Err(e),
                        _ => return Err(user("Error while waiting to download block")),
                    };
                    io::copy(&mut input, &mut output)
                        .map_err(|_| user("Error while copying data block to output file"))?;
                }
                output.flush().map_err(create)
            })();
            if result.is_err() {
                // Stop queued GETs before the scoped workers join. Keep the
                // other readers sharing this client's route limits active.
                crate::http_utils::HttpUtils::getClient().cancelPending(&cancelled);
            }
            result
        })
    }

    fn checkMd5(&self, response: &HtsgetResponse) -> HtsResult<()> {
        let Some(expectedMd5) = response.getMd5() else {
            if crate::command_line_program_native::warnEnabled() {
                crate::gatk_annotation_plugin_native::warning(
                    "HtsgetReader", format_args!("No md5 digest provided by response"),
                );
            }
            return Ok(());
        };
        // GATK checks the completed file after closing the output stream.
        let path = self.output()?;
        // Utils.calculatePathMD5 rejects non-regular files before opening
        // an input stream. Reopening a FIFO here could wait for a writer.
        if !path.is_file() {
            return Err(user("Unable to calculate md5 digest"));
        }
        let error = |_| user("Unable to calculate md5 digest");
        let file = File::open(path).map_err(error)?;
        let mut input = Md5CalculatingInputStream::fromReader(file, None);
        let mut buffer = [0u8; 65536];
        while input.readBuffer(&mut buffer).map_err(error)? != -1 {}
        input.close().map_err(error)?;
        let actualMd5 = input.md5().map_err(error)?;
        if actualMd5 != expectedMd5 {
            return Err(user(format!(
                "Expected md5: {expectedMd5} did not match actual md5: {actualMd5}"
            )));
        }
        Ok(())
    }

    pub fn writeResponse(&self, response: &HtsgetResponse) -> HtsResult<()> {
        self.writeNullableResponse(Some(response))
    }

    fn writeNullableResponse(&self, response: Option<&HtsgetResponse>) -> HtsResult<()> {
        // The local command may be invoked repeatedly in one process. Keep
        // its block files until all worker threads and the MD5 check finish,
        // without marking unrelated tools' temporary files for removal.
        let cleanup = Arc::new(DeleteOnExitPathHook::scoped());
        if self.readerThreads.get() > 1 {
            self.getDataParallel(response.ok_or_else(nullResponse)?, &cleanup)?;
        } else {
            self.getData(response, &cleanup)?;
        }
        info(format_args!("Successfully wrote to: {}", self.output()?.display()));
        if self.checkMd5 {
            self.checkMd5(response.ok_or_else(nullResponse)?)?;
        }
        Ok(())
    }

    /// Use the same shared HTTP client as Block::getData.
    pub fn doWorkWithClient(&self, request: &HtsgetRequestBuilder) -> HtsResult<()> {
        self.download(request, HttpUtils::getClient())
    }

    fn download(
        &self,
        request: &HtsgetRequestBuilder,
        client: &'static CloseableHttpClient,
    ) -> HtsResult<()> {
        use crate::http_utils::{readTextEntity, TextError};
        let reqURI = request.toURI()?;
        let failed = |_| user(format!("IOException during htsget download for {reqURI}"));
        let response = client.execute(&reqURI, &[]).map_err(failed)?;
        let status = i32::from(response.status);
        let body = readTextEntity(response)
            .map_err(|error| match error {
                TextError::Io(cause) => failed(cause),
                TextError::Unsupported => crate::htsget_response::unsupported(),
            })?
            .ok_or_else(|| Failure(
                3,
                r#"java.lang.NullPointerException: Cannot invoke "org.apache.http.HttpEntity.getContentEncoding()" because "entity" is null"#.into(),
            ))?;
        self.handleTicket(&reqURI, Some(status), &body)
    }

    /// Also accept a caller-owned transport for an already decoded ticket.
    pub fn doWork(
        &self,
        request: &HtsgetRequestBuilder,
        get: impl FnOnce(&str) -> io::Result<(Option<i32>, String)>,
    ) -> HtsResult<()> {
        let reqURI = request.toURI()?;
        let (status, jsonBody) = get(&reqURI)
            .map_err(|_| user(format!("IOException during htsget download for {reqURI}")))?;
        self.handleTicket(&reqURI, status, &jsonBody)
    }

    fn handleTicket(&self, reqURI: &str, status: Option<i32>, jsonBody: &str) -> HtsResult<()> {
        // Both readValue calls are inside HtsgetReader's IOException catch.
        // Keep block retrieval and unsupported transport errors out of it.
        let mappingError = |error: Failure| {
            if error.0 == 2 {
                user(format!("IOException during htsget download for {reqURI}"))
            } else {
                error
            }
        };
        match status {
            None => Err(user(format!(
                "htsget server response did not contain status line for request {reqURI}"
            ))),
            Some(code @ 400..=499) => {
                let err = HtsgetErrorResponse::parseNullable(jsonBody).map_err(mappingError)?
                    .ok_or_else(|| Failure(3, concat!(
                        "java.lang.NullPointerException: Cannot invoke ",
                        "\"org.broadinstitute.hellbender.tools.htsgetreader.HtsgetErrorResponse.getError()\" ",
                        "because \"err\" is null",
                    ).into()))?;
                Err(user(format!(
                    "Invalid request {reqURI}, received error code: {code}, error type: {}, message: {}",
                    err.getError().unwrap_or("null"),
                    err.getMessage().unwrap_or("null")
                )))
            }
            Some(200) => {
                let response = HtsgetResponse::parseNullable(jsonBody).map_err(mappingError)?;
                self.writeNullableResponse(response.as_ref())
            }
            Some(code) => Err(user(format!(
                "Unrecognized status code: {code} for request {reqURI}"
            ))),
        }
    }
}

pub(crate) use cli::run_os;

mod cli {
    use super::*;
    use crate::{
        apply_bqsr_unique_arguments::integer,
        command_line_program_native::{warnEnabled, withVerbosity},
        htsget_class::HtsgetClass,
        htsget_format::HtsgetFormat,
        htsget_request_field::HtsgetRequestField,
        main_program::ToolUsage,
        queryname_sam::run_cli_with_usage,
        simple_interval::SimpleInterval,
        tool_status::{ToolStatus, warnOnToolStatus},
    };
    use ruhtsjdk::htsjdk::samtools::util::htsget::HtsgetBlock;
    use rupicard_barclay::argparser::command_line_argument_parser::{
        ArgumentSpec as Spec, ParsedArguments,
    };
    use rupicard_jdk::java::io::file::file_name;
    use std::{ffi::OsString, fmt::Display, process::ExitCode, str::FromStr};

    // HtsgetReader extends CommandLineProgram. Its output is java.io.File,
    // and the original declaration uses O as the full name and output as its alias.
    const OPTIONS: &[Spec<'static>] = &[
        Spec::new("O", "output", false, false),
        Spec::new(URL_LONG_NAME, URL_LONG_NAME, false, false),
        Spec::new(ID_LONG_NAME, ID_LONG_NAME, false, false),
        Spec::new(FORMAT_LONG_NAME, FORMAT_LONG_NAME, false, false),
        Spec::new(CLASS_LONG_NAME, CLASS_LONG_NAME, false, false),
        Spec::new("intervals", "L", false, false),
        Spec::new(FIELDS_LONG_NAME, FIELDS_LONG_NAME, false, true),
        Spec::new(TAGS_LONG_NAME, TAGS_LONG_NAME, false, true),
        Spec::new(NOTAGS_LONG_NAME, NOTAGS_LONG_NAME, false, true),
        Spec::new(NUM_THREADS_LONG_NAME, NUM_THREADS_LONG_NAME, false, false),
        Spec::new(CHECK_MD5_LONG_NAME, CHECK_MD5_LONG_NAME, true, false),
        Spec::new("tmp-dir", "", false, false).taggable(),
        Spec::new("verbosity", "verbosity", false, false),
        Spec::new("QUIET", "", true, false),
        Spec::new("use-jdk-deflater", "jdk-deflater", true, false),
        Spec::new("use-jdk-inflater", "jdk-inflater", true, false),
        Spec::new("gcs-max-retries", "gcs-retries", false, false),
        Spec::new("gcs-project-for-requester-pays", "", false, false),
        Spec::new(crate::config_factory_native::GATK_CONFIG_FILE_OPTION, "", false, false),
    ];

    fn badValue(name: &str, raw: &str, kind: &str) -> Failure {
        Failure(1, format!(
            "Argument {name} has a bad value: {raw}. Failure constructing '{kind}' from the string '{raw}'."
        ))
    }

    fn enumValue<T: FromStr + Display>(
        name: &str, raw: &str, kind: &str, choices: &[T],
    ) -> HtsResult<T> {
        raw.parse().map_err(|_| {
            let choices = choices.iter().map(ToString::to_string).collect::<Vec<_>>().join(", ");
            Failure(1, format!(
                "Argument {name} has a bad value: {raw}. '{raw}' is not a valid value for {kind}. Allowed values are Possible values: {{{choices}}} "
            ))
        })
    }

    fn intArgument(args: &ParsedArguments<'_>, name: &str, alias: &str) -> HtsResult<Option<i32>> {
        match args.get(name) {
            None => Ok(None),
            Some("null") => Err(Failure(1, format!(
                "Illegal argument value: Argument '{alias}/{name}' is not a nullable argument type."
            ))),
            Some(raw) => integer(name, raw).map(Some),
        }
    }

    struct Bound {
        request: HtsgetRequestBuilder,
        readerThreads: NonZeroUsize,
    }

    fn bind(args: &ParsedArguments<'_>) -> HtsResult<Bound> {
        // Resolve values before the required-argument pass. Request-specific
        // validation runs later in doWork, after CommandLineProgram startup.
        let threads = intArgument(args, NUM_THREADS_LONG_NAME, NUM_THREADS_LONG_NAME)?.unwrap_or(1);
        let readerThreads = usize::try_from(threads).ok().and_then(NonZeroUsize::new)
            .ok_or_else(|| Failure(1, format!(
                "Argument reader-threads has a bad value: {threads}. minimum allowed value 1"
            )))?;
        let dataClass = args.get(CLASS_LONG_NAME).filter(|&v| v != "null")
            .map(|s| enumValue(CLASS_LONG_NAME, s, "HtsgetClass", HtsgetClass::values()))
            .transpose()?;
        let fields = args.values(FIELDS_LONG_NAME).iter()
            .map(|s| enumValue(FIELDS_LONG_NAME, s, "HtsgetRequestField", HtsgetRequestField::values()))
            .collect::<HtsResult<Vec<_>>>()?;
        let format = args.get(FORMAT_LONG_NAME).filter(|&v| v != "null")
            .map(|s| enumValue(FORMAT_LONG_NAME, s, "HtsgetFormat", HtsgetFormat::values()))
            .transpose()?;
        if let Some(raw) = args.get(URL_LONG_NAME).filter(|&v| v != "null") {
            // The URI constructor on this transport data type only validates
            // the spelling. No network I/O belongs in argument conversion.
            HtsgetBlock::new(raw, None, None).map_err(|_| badValue(URL_LONG_NAME, raw, "URI"))?;
        }
        let interval = args.get("intervals").filter(|&v| v != "null")
            .map(|s| SimpleInterval::parse(Some(s))
                .map_err(|_| badValue("intervals", s, "SimpleInterval")))
            .transpose()?;
        intArgument(args, "gcs-max-retries", "gcs-retries")?;
        withVerbosity(args.get("verbosity").filter(|&v| v != "null"), || Ok(()))?;
        for name in ["O", URL_LONG_NAME, ID_LONG_NAME] {
            if !args.has(name) {
                return Err(Failure(1, format!(
                    "Argument {name} was missing: Argument '{name}' is required"
                )));
            }
        }
        let request = HtsgetRequestBuilder::new(
            args.get(URL_LONG_NAME).expect("required URI"),
            args.get(ID_LONG_NAME).expect("required ID"),
        )
        .withFormat(format)
        .withDataClass(dataClass)
        .withInterval(interval)
        .withFields(fields)
        .withTags(args.values(TAGS_LONG_NAME).iter().map(String::as_str))
        .withNotags(args.values(NOTAGS_LONG_NAME).iter().map(String::as_str));
        Ok(Bound { request, readerThreads })
    }

    fn doWork(
        reader: &HtsgetReader,
        request: &HtsgetRequestBuilder,
        client: &'static CloseableHttpClient,
    ) -> HtsResult<()> {
        if request.getEndpoint() == "null" || request.getID() == "null" {
            // In the Java builder, the class restriction precedes id.endsWith.
            // The tag intersection and URI checks follow it.
            if request.getID() == "null" && request.getFormat().is_some() {
                if request.getDataClass() == Some(HtsgetClass::header) {
                    request.validateRequest()?;
                }
                return Err(Failure(3, concat!(
                    "java.lang.NullPointerException: Cannot invoke \"String.endsWith(String)\" ",
                    "because \"this.id\" is null",
                ).into()));
            }
            request.validateRequest()?;
            if request.getEndpoint() == "null" {
                return Err(Failure(3, "java.lang.IllegalArgumentException: \"uri\" parameter is null.".into()));
            }
            return Err(Failure(3, "java.lang.IllegalArgumentException: \"segments\" parameter is null.".into()));
        }
        reader.download(request, client)
    }

    fn execute(args: &ParsedArguments<'_>, temp: Option<&Path>, bound: Bound) -> HtsResult<()> {
        withVerbosity(args.get("verbosity"), || {
            if warnEnabled() {
                warnOnToolStatus("HtsgetReader", ToolStatus::Experimental);
            }
            let reader = HtsgetReader {
                outputFile: args.get("O").filter(|&s| s != "null").map(|s| PathBuf::from(file_name(s))),
                tempDir: temp.map(Path::to_path_buf),
                readerThreads: bound.readerThreads,
                checkMd5: args.get(CHECK_MD5_LONG_NAME) == Some("true"),
            };
            // CommandLineProgram.runTool emits all three stages even in QUIET
            // mode. Report shutdown after serial or parallel cleanup on errors.
            info(format_args!("Initializing engine"));
            let client = reader.onStartup();
            info(format_args!("Done initializing engine"));
            let result = doWork(&reader, &bound.request, client);
            info(format_args!("Shutting down engine"));
            result
        })
    }

    pub(crate) fn run_os(args: &[OsString]) -> ExitCode {
        let usage = ToolUsage::HtsgetReader;
        run_cli_with_usage(
            args, OPTIONS, crate::gkl_bgzf::Level::Launcher, Some(usage),
            |args| {
                for warning in &args.warnings {
                    eprintln!("{warning}");
                }
                let result = bind(args);
                if matches!(&result, Err(error) if error.0 == 1) {
                    usage.print_parse_error_usage();
                }
                let bound = result?;
                if args.get("verbosity") == Some("null") {
                    return Err(Failure(3, "java.lang.NullPointerException".into()));
                }
                Ok(bound)
            },
            execute,
        )
    }
}
