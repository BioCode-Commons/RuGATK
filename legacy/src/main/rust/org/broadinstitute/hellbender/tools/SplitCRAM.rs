//! GATK 4.7.0.0 SplitCRAM. HTSJDK reads and writes each complete CRAM container.
#![allow(non_snake_case)]
use crate::command_line_program::{self as program, Argument, Cardinality, ExperimentalCommand};
use crate::java_stack_trace::{self as trace, AtJavaSite, Site};
use crate::reference_types::{exception_if, Failure, HtsResult};
use jni::{objects::JObject, JNIEnv};
use std::ffi::OsString;

pub const DEFAULT_SHARD_RECORDS: i64 = 10_000_000;
const NUMERATOR_FORMAT: &str = "%[0-9]*d";
const CRAM_IO: &str = "htsjdk/samtools/cram/build/CramIO";
const FIELDS: &[Argument] = &[
    Argument {
        name: "input",
        short: "I",
        kind: "GATKPath",
        doc: "input cram file to split",
        cardinality: Cardinality::Required,
    },
    Argument {
        name: "output",
        short: "O",
        kind: "String",
        doc: "output cram file template. should contain %d, which will be replaced by shard index",
        cardinality: Cardinality::ReleaseDefault("output_%04d.cram"),
    },
    Argument {
        name: "shard-records",
        short: "",
        kind: "Long",
        doc: "minimum threshold for number of records per shard.",
        cardinality: Cardinality::ReleaseDefault("10000000"),
    },
    Argument {
        name: "shard-max-output-count",
        short: "",
        kind: "Integer",
        doc: "maximal number of output shards to output.",
        cardinality: Cardinality::ReleaseDefault("0"),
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

struct SplitCRAM {
    cramInput: Option<Option<String>>,
    cramOutputTemplate: Option<String>,
    shardRecords: i64,
    shardMaxOutputCount: i32,
    shard: i32,
}
impl Default for SplitCRAM {
    fn default() -> Self {
        Self {
            cramInput: None,
            cramOutputTemplate: Some("output_%04d.cram".into()),
            shardRecords: DEFAULT_SHARD_RECORDS,
            shardMaxOutputCount: 0,
            shard: 0,
        }
    }
}
impl ExperimentalCommand for SplitCRAM {
    const TOOL: &'static str = "SplitCRAM";
    const OWNER: &'static str = "org.broadinstitute.hellbender.tools.SplitCRAM";
    const SUMMARY: &'static str =
        "Splits CRAM files efficiently by taking advantage of their container based structure";
    const FIELDS: &'static [Argument] = FIELDS;
    fn bind(&mut self, env: &mut JNIEnv, field: &Argument, value: Option<String>) -> HtsResult<()> {
        match field.name {
            "input" => self.cramInput = Some(value),
            "output" => self.cramOutputTemplate = value,
            "shard-max-output-count" => {
                self.shardMaxOutputCount = program::integerValue(env, field, value.as_deref())?
            }
            "shard-records" => {
                let raw = value.as_deref().unwrap_or("null");
                let val = env.new_string(raw)?;
                self.shardRecords = match env.call_static_method(
                    "java/lang/Long",
                    "parseLong",
                    "(Ljava/lang/String;)J",
                    &[(&val).into()],
                ) {
                    Ok(v) => v.j()?,
                    Err(e) => {
                        if exception_if(env, "java/lang/NumberFormatException")?.is_some() {
                            return Err(Failure(1,format!("Argument {} has a bad value: {raw}. Failure constructing 'Long' from the string '{raw}'.",field.name)));
                        }
                        return Err(e.into());
                    }
                }
            }
            _ => unreachable!("unexpected SplitCRAM argument"),
        }
        Ok(())
    }
    fn validate(&self) -> HtsResult<()> {
        if self.cramInput.is_none() {
            return Err(Failure(
                1,
                "Argument input was missing: Argument 'input' is required".into(),
            ));
        }
        Ok(())
    }
    fn execute(&mut self, env: &mut JNIEnv) -> HtsResult<Option<i32>> {
        program::toolInfo(env, Self::OWNER, "Initializing engine")?;
        let result = (|| {
            self.onStartup(env)
                .map_err(|error| program::runToolException(env, error, 148))?;
            program::toolInfo(env, Self::OWNER, "Done initializing engine")?;
            self.doWork(env)
                .map_err(|error| program::runToolException(env, error, 150))
        })();
        let shutdown = program::toolInfo(env, Self::OWNER, "Shutting down engine");
        result.and(shutdown)?;
        Ok(None)
    }
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(SplitCRAM::OWNER, method, "SplitCRAM.java", line)
}
fn work(line: i32) -> Site {
    site("doWork", line)
}

impl SplitCRAM {
    fn onStartup(&self, env: &mut JNIEnv) -> HtsResult<()> {
        let pattern = env.new_string(NUMERATOR_FORMAT)?;
        let pattern = env
            .call_static_method(
                "java/util/regex/Pattern",
                "compile",
                "(Ljava/lang/String;)Ljava/util/regex/Pattern;",
                &[(&pattern).into()],
            )?
            .l()?;
        let input = match &self.cramOutputTemplate {
            Some(s) => JObject::from(env.new_string(s)?),
            None => JObject::null(),
        };
        let matcher = env
            .call_method(
                pattern,
                "matcher",
                "(Ljava/lang/CharSequence;)Ljava/util/regex/Matcher;",
                &[(&input).into()],
            )
            .at(env, site("onStartup", 83))?
            .l()?;
        if !env
            .call_method(matcher, "find", "()Z", &[])
            .at(env, site("onStartup", 83))?
            .z()?
        {
            let message = format!(
                "output template missing a %d enumerator formatter: {}",
                self.cramOutputTemplate.as_deref().unwrap_or("null")
            );
            env.throw_new("java/lang/IllegalArgumentException", message)?;
            return Err(site("onStartup", 84).propagates(env, jni::errors::Error::JavaException));
        }
        Ok(())
    }
    fn nextOutputStream<'j>(&mut self, env: &mut JNIEnv<'j>) -> HtsResult<JObject<'j>> {
        let args = env.new_object_array(1, "java/lang/Object", JObject::null())?;
        let n = self.shard;
        self.shard = self.shard.wrapping_add(1);
        let n = env
            .call_static_method(
                "java/lang/Integer",
                "valueOf",
                "(I)Ljava/lang/Integer;",
                &[n.into()],
            )?
            .l()?;
        env.set_object_array_element(&args, 0, &n)?;
        let format = env.new_string(
            self.cramOutputTemplate
                .as_deref()
                .expect("validated output template"),
        )?;
        let filename = env
            .call_static_method(
                "java/lang/String",
                "format",
                "(Ljava/lang/String;[Ljava/lang/Object;)Ljava/lang/String;",
                &[(&format).into(), (&args).into()],
            )
            .at(env, site("nextOutputStream", 136))?
            .l()?;
        let raw: String = env
            .get_string(&jni::objects::JString::from(filename))?
            .into();
        let stream =
            crate::gatk_path::getOutputStream(env, &raw).at(env, site("nextOutputStream", 139))?;
        env.new_object(
            "java/io/BufferedOutputStream",
            "(Ljava/io/OutputStream;)V",
            &[(&stream).into()],
        )
        .at(env, site("nextOutputStream", 139))
    }
    fn doWork(&mut self, env: &mut JNIEnv) -> HtsResult<()> {
        let Some(raw) = self.cramInput.as_ref().and_then(Option::as_deref) else {
            env.throw_new("java/lang/NullPointerException", r#"Cannot invoke "org.broadinstitute.hellbender.engine.GATKPath.getInputStream()" because "this.cramInput" is null"#)?;
            return Err(work(91).propagates(env, jni::errors::Error::JavaException));
        };
        let input = crate::gatk_path::getInputStream(env, raw).at(env, work(91))?;
        let buffered = env
            .new_object(
                "java/io/BufferedInputStream",
                "(Ljava/io/InputStream;)V",
                &[(&input).into()],
            )
            .at(env, work(91))?;
        let iterator = env
            .new_object(
                "htsjdk/samtools/cram/build/CramContainerIterator",
                "(Ljava/io/InputStream;)V",
                &[(&buffered).into()],
            )
            .at(env, work(91))?;
        let result = withClose(env, &iterator, (127, 91), |env| {
            let header = env
                .call_method(
                    &iterator,
                    "getCramHeader",
                    "()Lhtsjdk/samtools/cram/structure/CramHeader;",
                    &[],
                )
                .at(env, work(94))?
                .l()?;
            while hasNext(env, &iterator).at(env, work(97))? {
                env.with_local_frame(24, |env| -> HtsResult<()> {
                    let out = self.nextOutputStream(env).at(env, work(100))?;
                    withClose(env, &out, (125, 100), |env| {
                        env.call_static_method(
                            CRAM_IO, "writeCramHeader",
                            "(Lhtsjdk/samtools/cram/structure/CramHeader;Ljava/io/OutputStream;)J",
                            &[(&header).into(), (&out).into()],
                        ).at(env, work(103))?;
                        let version = env.call_method(
                            &header, "getCRAMVersion", "()Lhtsjdk/samtools/cram/common/CRAMVersion;", &[],
                        ).at(env, work(104))?.l()?;
                        let sam = env.call_method(
                            &iterator, "getSamFileHeader", "()Lhtsjdk/samtools/SAMFileHeader;", &[],
                        ).at(env, work(104))?.l()?;
                        env.call_static_method(
                            "htsjdk/samtools/cram/structure/Container", "writeSAMFileHeaderContainer",
                            "(Lhtsjdk/samtools/cram/common/CRAMVersion;Lhtsjdk/samtools/SAMFileHeader;Ljava/io/OutputStream;)J",
                            &[(&version).into(), (&sam).into(), (&out).into()],
                        ).at(env, work(104))?;
                        let mut records = 0i64;
                        while hasNext(env, &iterator).at(env, work(108))? && records < self.shardRecords {
                            let count = env.with_local_frame(16, |env| -> HtsResult<i32> {
                                let container = env.call_method(
                                    &iterator, "next", "()Lhtsjdk/samtools/cram/structure/Container;", &[],
                                ).at(env, work(111))?.l()?;
                                env.call_method(
                                    &container, "write",
                                    "(Lhtsjdk/samtools/cram/common/CRAMVersion;Ljava/io/OutputStream;)I",
                                    &[(&version).into(), (&out).into()],
                                ).at(env, work(114))?;
                                let meta = env.call_method(
                                    container, "getContainerHeader", "()Lhtsjdk/samtools/cram/structure/ContainerHeader;", &[],
                                ).at(env, work(117))?.l()?;
                                Ok(env.call_method(meta, "getNumberOfRecords", "()I", &[]).at(env, work(117))?.i()?)
                            })?;
                            records = records.wrapping_add(i64::from(count));
                        }
                        env.call_static_method(
                            CRAM_IO, "writeCramEOF",
                            "(Lhtsjdk/samtools/cram/common/CRAMVersion;Ljava/io/OutputStream;)J",
                            &[(&version).into(), (&out).into()],
                        ).at(env, work(120))?;
                        Ok(())
                    })
                })?;
                // The Java source initializes shardOuputCount inside the outer loop.
                if self.shardMaxOutputCount != 0 && 1 >= self.shardMaxOutputCount {
                    break;
                }
            }
            Ok(())
        });
        if result.is_err() {
            if let Some(err) = exception_if(env, "java/io/IOException")? {
                return Err(trace::io_wrapper(env, &err, work(128))?);
            }
        }
        result
    }
}
fn hasNext(env: &mut JNIEnv, iterator: &JObject) -> HtsResult<bool> {
    Ok(env.call_method(iterator, "hasNext", "()Z", &[])?.z()?)
}

fn withClose<'j, T>(
    env: &mut JNIEnv<'j>,
    stream: &JObject,
    close_lines: (i32, i32),
    body: impl FnOnce(&mut JNIEnv<'j>) -> HtsResult<T>,
) -> HtsResult<T> {
    let outcome = body(env);
    let pending = if env.exception_check()? {
        let exc = env.exception_occurred()?;
        env.exception_clear()?;
        Some(exc)
    } else {
        None
    };
    let close_line = if outcome.is_ok() {
        close_lines.0
    } else {
        close_lines.1
    };
    let close = env
        .call_method(stream, "close", "()V", &[])
        .at(env, work(close_line));
    if let Some(primary) = pending {
        if env.exception_check()? {
            let suppressed = env.exception_occurred()?;
            env.exception_clear()?;
            env.call_method(
                &primary,
                "addSuppressed",
                "(Ljava/lang/Throwable;)V",
                &[(&suppressed).into()],
            )?;
        }
        env.throw(primary)?;
    } else if outcome.is_err() && close.is_err() && env.exception_check()? {
        env.exception_clear()?;
    }
    match outcome {
        Ok(v) => {
            close?;
            Ok(v)
        }
        Err(err) => Err(err),
    }
}
pub fn run_os(args: &[OsString]) -> std::process::ExitCode {
    use std::process::ExitCode;
    match crate::htsjdk_io::variant_command().and_then(|mut worker|worker.arg("SplitCRAM").args(args).status().map_err(|e|e.to_string())) {
        Ok(status)=>ExitCode::from(status.code().and_then(|v|v.try_into().ok()).unwrap_or(1)),
        Err(error)=>{eprintln!("{error}");ExitCode::FAILURE}
    }
}
pub fn run_worker_os(env:&mut JNIEnv,args:&[OsString])->std::process::ExitCode {
    program::runExperimentalCommand::<SplitCRAM>(env,args)
}
