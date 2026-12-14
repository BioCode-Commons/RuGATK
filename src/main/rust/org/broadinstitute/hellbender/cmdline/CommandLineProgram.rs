//! upstream: src/main/java/org/broadinstitute/hellbender/cmdline/CommandLineProgram.java @ 0cde69e
//! status: partial
//! omitted: getMetricsFile, getDefaultHeaders and setDefaultHeaders (metrics files arrive
//!   with B5; the two default headers are recomputed from `commandLine` and `startDateTime`
//!   when needed); getToolkitShortName and getToolStatusWarning(false) (documentation and
//!   help output only); getCommandLineParser and getPluginDescriptors (Barclay runs in Java
//!   on the stock tool object, see rugatk/spi/args.rs)
//!
//! The abstract class becomes the trait [`CommandLineProgram`] (the methods a command
//! overrides) and the struct [`Clp`] (the fields Barclay sets on the stock tool object).
//! The template methods (`instanceMain`, `instanceMainPostParseArgs`, `runTool`) are free
//! functions over both. A `QUIET` of null (stock: a NullPointerException from unboxing) is
//! outside the native envelope.

use crate::java::lang::JStr::JStr;
use crate::org::broadinstitute::hellbender::cmdline::StandardArgumentDefinitions as SAD;
use crate::org::broadinstitute::hellbender::exceptions::UserException;
use crate::org::broadinstitute::hellbender::utils::help::HelpConstants;
use crate::org::broadinstitute::hellbender::utils::io::IOUtils;
use crate::org::broadinstitute::hellbender::utils::runtime::RuntimeUtils;
use crate::org::broadinstitute::hellbender::utils::{LoggingUtils, Utils};
use crate::rugatk::boundary::effects::{JValue, Text};
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown};
use crate::rugatk::boundary::wire::Handle;
use crate::rugatk::spi::args::{ArgValue, ArgumentService, CommandLineException, ParsedArgs};
use crate::rugatk::spi::runtime::{
    Invocation, Level, Query, QValue, RValue, RuntimeService, Stream, query,
};

/// The value of `instanceMain`: `None` is null, `Some(text)` is `String.valueOf(result)`.
pub type ToolResult = Option<Text>;

/// The fields of `CommandLineProgram` (and of the tool object) that the template methods use.
#[derive(Clone, Debug)]
pub struct Clp {
    /// `getClass().getName()`.
    pub class: &'static str,
    /// The stock tool object that Barclay parsed into.
    pub tool: Handle,
    /// `isBetaFeature()`.
    pub beta: bool,
    /// `isExperimentalFeature()`.
    pub experimental: bool,
    /// The stock parse, once `parseArgs` has run.
    pub args: Option<ParsedArgs>,
    pub commandLine: Option<JStr>,
    /// A `GATKPath`, or null.
    pub tmpDir: Handle,
    /// The `Log.LogLevel` constant name.
    pub VERBOSITY: JStr,
    pub QUIET: bool,
    pub useJdkDeflater: bool,
    pub useJdkInflater: bool,
    pub NIO_MAX_REOPENS: i32,
    pub NIO_PROJECT_FOR_REQUESTER_PAYS: Option<JStr>,
    /// The `ZonedDateTime` taken in `instanceMainPostParseArgs`.
    pub startDateTime: Handle,
}

impl Clp {
    pub fn new(class: &'static str, tool: Handle, beta: bool, experimental: bool) -> Clp {
        Clp {
            class,
            tool,
            beta,
            experimental,
            args: None,
            commandLine: None,
            tmpDir: Handle::NULL,
            VERBOSITY: JStr::from("INFO"),
            QUIET: false,
            useJdkDeflater: false,
            useJdkInflater: false,
            NIO_MAX_REOPENS: 0,
            NIO_PROJECT_FOR_REQUESTER_PAYS: None,
            startDateTime: Handle::NULL,
        }
    }

    /// `logger = LogManager.getLogger(this.getClass())`: the class's canonical name.
    pub fn logger(&self) -> String {
        self.class.replace('$', ".")
    }

    /// `getClass().getSimpleName()`.
    pub fn simple_name(&self) -> &'static str {
        let after_dot = self.class.rsplit('.').next().unwrap_or(self.class);
        after_dot.rsplit('$').next().unwrap_or(after_dot)
    }

    fn bind_common(&mut self, args: &ParsedArgs) -> JResult<()> {
        self.tmpDir = args
            .object(SAD::TMP_DIR_NAME)?
            .map_or(Handle::NULL, |(h, _)| h);
        self.VERBOSITY = args
            .enum_name(SAD::VERBOSITY_NAME)?
            .ok_or_else(|| Thrown::unsupported("--verbosity null"))?;
        self.QUIET = match args.values(SAD::QUIET_NAME)? {
            [ArgValue::Bool(b)] => *b,
            _ => return Err(Thrown::unsupported("--QUIET null")),
        };
        self.useJdkDeflater = args.bool(SAD::USE_JDK_DEFLATER_LONG_NAME)?;
        self.useJdkInflater = args.bool(SAD::USE_JDK_INFLATER_LONG_NAME)?;
        self.NIO_MAX_REOPENS = args.int(SAD::NIO_MAX_REOPENS_LONG_NAME)?;
        self.NIO_PROJECT_FOR_REQUESTER_PAYS =
            args.string(SAD::NIO_PROJECT_FOR_REQUESTER_PAYS_LONG_NAME)?;
        Ok(())
    }
}

/// The methods a command overrides.
pub trait CommandLineProgram {
    /// Reads the command's own `@Argument` fields from the stock parse.
    fn bind(&mut self, clp: &Clp, args: &ParsedArgs) -> JResult<()>;

    /// `customCommandLineValidation()`: `Some(messages)` when the command line is invalid.
    fn customCommandLineValidation(
        &mut self,
        _s: &mut Session,
        _clp: &mut Clp,
    ) -> JResult<Option<Vec<JStr>>> {
        Ok(None)
    }

    fn onStartup(&mut self, _s: &mut Session, _clp: &mut Clp) -> JResult<()> {
        Ok(())
    }

    fn doWork(&mut self, s: &mut Session, clp: &mut Clp) -> JResult<ToolResult>;

    fn onShutdown(&mut self, _s: &mut Session, _clp: &mut Clp) -> JResult<()> {
        Ok(())
    }
}

/// `instanceMain(String[] argv)`.
pub fn instanceMain(
    s: &mut Session,
    tool: &mut dyn CommandLineProgram,
    clp: &mut Clp,
    argv: &[JStr],
) -> JResult<ToolResult> {
    if !parseArgs(s, tool, clp, argv)? {
        // An information-only argument like help or version: `return 0`.
        return Ok(Some(Text::from("0")));
    }
    instanceMainPostParseArgs(s, tool, clp)
}

/// `parseArgs(String[] argv)`: the stock Barclay parse, then custom validation.
pub fn parseArgs(
    s: &mut Session,
    tool: &mut dyn CommandLineProgram,
    clp: &mut Clp,
    argv: &[JStr],
) -> JResult<bool> {
    let parsed = s.parse(clp.tool, argv)?;
    clp.commandLine = parsed.command_line.clone();
    if !parsed.ok {
        clp.args = Some(parsed);
        return Ok(false);
    }
    clp.bind_common(&parsed)?;
    tool.bind(clp, &parsed)?;
    clp.args = Some(parsed);
    if let Some(messages) = tool.customCommandLineValidation(s, clp)? {
        let mut m = JStr::from("Command Line Validation failed:");
        for (i, msg) in messages.iter().enumerate() {
            if i > 0 {
                m.push_str(", ");
            }
            m.push_jstr(msg);
        }
        return Err(s.raise(Thrown::new(&CommandLineException, m)));
    }
    Ok(true)
}

fn now(s: &mut Session) -> JResult<Handle> {
    s.invoke_last(&[Invocation::call_static(
        "java.time.ZonedDateTime",
        "now",
        &[],
        vec![],
    )])?
    .handle()
}

/// `instanceMainPostParseArgs()`.
pub fn instanceMainPostParseArgs(
    s: &mut Session,
    tool: &mut dyn CommandLineProgram,
    clp: &mut Clp,
) -> JResult<ToolResult> {
    // Provide one temp directory if the caller didn't.
    if clp.tmpDir.is_null() {
        let dir = s
            .query(&[Query::with(query::SYSTEM_PROPERTY, "java.io.tmpdir")])?
            .remove(0)?
            .into_str()?;
        clp.tmpDir = s
            .invoke_last(&[Invocation::construct(
                "org.broadinstitute.hellbender.engine.GATKPath",
                &["java.lang.String"],
                vec![dir.map_or(JValue::Null, JValue::Str)],
            )])?
            .handle()?;
    }

    // The default headers (StringHeader(commandLine), "Started on: " + date) are built from
    // these two values when a metrics file needs them.
    clp.startDateTime = now(s)?;

    LoggingUtils::setLoggingLevel(s, &clp.VERBOSITY.to_string_lossy())?;

    // Set the temp directory as a Java property, checking existence and read/write access.
    let p = s
        .invoke_last(&[Invocation::call_on(
            clp.tmpDir,
            "org.broadinstitute.hellbender.engine.GATKPath",
            "toPath",
            &[],
            vec![],
        )])?
        .handle()?;
    if let Err(e) = set_tmp_dir(s, clp, p) {
        if e.is_instance_of("java.nio.file.AccessDeniedException")
            || e.is_instance_of("java.nio.file.NoSuchFileException")
        {
            let t = UserException::BadTempDir::new_path(
                s,
                p,
                Some(&JStr::from("should exist and have read/write access")),
                e,
            )?;
            return Err(s.raise(t));
        }
        if e.is_instance_of("java.io.IOException") {
            let msg = e.get_message();
            let t = UserException::BadTempDir::new_path(s, p, msg.as_ref(), e)?;
            return Err(s.raise(t));
        }
        return Err(e);
    }

    // Set defaults (not controllable by the user).
    if !clp.useJdkDeflater {
        s.invoke_effect(&[
            Invocation::construct("com.intel.gkl.compression.IntelDeflaterFactory", &[], vec![]),
            Invocation::call_static(
                "htsjdk.samtools.util.BlockCompressedOutputStream",
                "setDefaultDeflaterFactory",
                &["htsjdk.samtools.util.zip.DeflaterFactory"],
                vec![JValue::Result(0)],
            ),
        ])?;
    }
    if !clp.useJdkInflater {
        s.invoke_effect(&[
            Invocation::construct("com.intel.gkl.compression.IntelInflaterFactory", &[], vec![]),
            Invocation::call_static(
                "htsjdk.samtools.util.BlockGunzipper",
                "setDefaultInflaterFactory",
                &["htsjdk.samtools.util.zip.InflaterFactory"],
                vec![JValue::Result(0)],
            ),
        ])?;
    }

    s.invoke_effect(&[Invocation::call_static(
        "org.broadinstitute.hellbender.utils.gcs.BucketUtils",
        "setGlobalNIODefaultOptions",
        &["int", "java.lang.String"],
        vec![
            JValue::Int(clp.NIO_MAX_REOPENS),
            clp.NIO_PROJECT_FOR_REQUESTER_PAYS
                .clone()
                .map_or(JValue::Null, JValue::Str),
        ],
    )])?;

    if !clp.QUIET {
        printStartupMessage(s, clp)?;
    }

    warnOnToolStatus(s, clp)?;

    let result = runTool(s, tool, clp);

    // Emit the time even if the program throws.
    if !clp.QUIET {
        // An exception in a finally block replaces the pending one.
        print_done(s, clp)?;
    }
    result
}

fn print_done(s: &mut Session, clp: &Clp) -> JResult<()> {
    let end = now(s)?;
    let millis = s
        .invoke_last(&[
            Invocation::call_static(
                "java.time.Duration",
                "between",
                &["java.time.temporal.Temporal", "java.time.temporal.Temporal"],
                vec![JValue::Obj(clp.startDateTime), JValue::Obj(end)],
            ),
            Invocation::call_on_result(0, "java.time.Duration", "toMillis", &[], vec![]),
        ])?
        .long()?;
    let elapsed_minutes = millis as f64 / (1000f64 * 60f64);
    let date = Utils::getDateTimeForDisplay(s, end)?;
    let line = Text::new()
        .lit("[")
        .append(date)
        .lit("] ")
        .lit(clp.class)
        .lit(" done. Elapsed time: ")
        .decimal("#,##0.00", elapsed_minutes)
        .lit(" minutes.");
    s.println(Stream::Err, line)?;
    let total = s
        .query(&[Query::new(query::RUNTIME_TOTAL_MEMORY)])?
        .remove(0)?
        .into_long()?;
    s.println(Stream::Err, format!("Runtime.totalMemory()={total}"))?;
    s.release(&[end])
}

/// The try block of `instanceMainPostParseArgs` that sets `java.io.tmpdir`.
fn set_tmp_dir(s: &mut Session, clp: &Clp, p: Handle) -> JResult<()> {
    s.invoke_last(&[
        Invocation::call_on(p, "java.nio.file.Path", "getFileSystem", &[], vec![]),
        Invocation::call_on_result(0, "java.nio.file.FileSystem", "provider", &[], vec![]),
        Invocation::call_on_result(
            1,
            "java.nio.file.spi.FileSystemProvider",
            "checkAccess",
            &["java.nio.file.Path", "java.nio.file.AccessMode[]"],
            vec![
                JValue::Obj(p),
                JValue::Array {
                    component: "java.nio.file.AccessMode".into(),
                    elements: vec![
                        JValue::Enum {
                            class: "java.nio.file.AccessMode".into(),
                            name: "READ".into(),
                        },
                        JValue::Enum {
                            class: "java.nio.file.AccessMode".into(),
                            name: "WRITE".into(),
                        },
                    ],
                },
            ],
        ),
    ])?;
    tryToWriteAnExecutableFileAndWarnOnFailure(s, clp, p)?;
    let dir = IOUtils::getAbsolutePathWithoutFileProtocol(s, p)?;
    s.set_property("java.io.tmpdir", Some(&dir))
}

/// The try block of `tryToWriteAnExecutableFileAndWarnOnFailure`; sets `temp` when the file
/// was created.
fn write_executable(s: &mut Session, clp: &Clp, p: Handle, temp: &mut Handle) -> JResult<()> {
    let posix = s
        .invoke_last(&[
            Invocation::call_on(p, "java.nio.file.Path", "getFileSystem", &[], vec![]),
            Invocation::call_on_result(
                0,
                "java.nio.file.FileSystem",
                "supportedFileAttributeViews",
                &[],
                vec![],
            ),
            Invocation::call_on_result(
                1,
                "java.util.Set",
                "contains",
                &["java.lang.Object"],
                vec![JValue::Str("posix".into())],
            ),
        ])?
        .bool()?;
    if !posix {
        return Ok(());
    }
    *temp = s
        .invoke_last(&[Invocation::call_static(
            "java.nio.file.Files",
            "createTempFile",
            &[
                "java.nio.file.Path",
                "java.lang.String",
                "java.lang.String",
                "java.nio.file.attribute.FileAttribute[]",
            ],
            vec![
                JValue::Obj(p),
                JValue::Str("gatk_exec_test".into()),
                JValue::Null,
                JValue::Array {
                    component: "java.nio.file.attribute.FileAttribute".into(),
                    elements: vec![],
                },
            ],
        )])?
        .handle()?;
    let perm = |name: &str| JValue::Enum {
        class: "java.nio.file.attribute.PosixFilePermission".into(),
        name: name.into(),
    };
    let executable = s
        .invoke_last(&[
            Invocation::call_static(
                "java.util.EnumSet",
                "of",
                &["java.lang.Enum", "java.lang.Enum", "java.lang.Enum"],
                vec![
                    perm("OWNER_EXECUTE"),
                    perm("GROUP_EXECUTE"),
                    perm("OTHERS_EXECUTE"),
                ],
            ),
            Invocation::call_static(
                "java.nio.file.Files",
                "getPosixFilePermissions",
                &["java.nio.file.Path", "java.nio.file.LinkOption[]"],
                vec![
                    JValue::Obj(*temp),
                    JValue::Array {
                        component: "java.nio.file.LinkOption".into(),
                        elements: vec![],
                    },
                ],
            ),
            Invocation::call_on_result(
                1,
                "java.util.Set",
                "addAll",
                &["java.util.Collection"],
                vec![JValue::Result(0)],
            ),
            Invocation::call_static(
                "java.nio.file.Files",
                "setPosixFilePermissions",
                &["java.nio.file.Path", "java.util.Set"],
                vec![JValue::Obj(*temp), JValue::Result(1)],
            ),
            Invocation::call_static(
                "java.nio.file.Files",
                "isExecutable",
                &["java.nio.file.Path"],
                vec![JValue::Obj(*temp)],
            ),
        ])?
        .bool()?;
    if !executable {
        s.log(
            &clp.logger(),
            Level::Warn,
            "User has permissions to create executable files within the configured temporary directory, \
             but cannot execute those files. It is possible the directory has been mounted using the \
             'noexec' flag. This can cause issues for some GATK tools. You can specify a different \
             directory using --tmp-dir",
        )?;
    }
    Ok(())
}

/// `tryToWriteAnExecutableFileAndWarnOnFailure(Path p)`.
fn tryToWriteAnExecutableFileAndWarnOnFailure(
    s: &mut Session,
    clp: &Clp,
    p: Handle,
) -> JResult<()> {
    let mut temp = Handle::NULL;
    let mut pending: Option<Thrown> = None;
    if let Err(e) = write_executable(s, clp, p, &mut temp) {
        if e.is_internal() || !e.is_instance_of("java.lang.Exception") {
            pending = Some(e);
        } else {
            let logger = clp.logger();
            s.log(
                &logger,
                Level::Warn,
                "Cannot create executable files within the configured temporary directory. It is possible \
                 this user does not have the proper permissions to execute files within this directory. \
                 This can cause issues for some GATK tools. You can specify a different directory using \
                 --tmp-dir",
            )?;
            s.log_object_thrown(&logger, Level::Debug, &e)?;
        }
    }
    // finally: make sure we clean up the test file (`deleteIfExists(null)` throws in Java).
    let deleted = s.invoke_last(&[Invocation::call_static(
        "java.nio.file.Files",
        "deleteIfExists",
        &["java.nio.file.Path"],
        vec![if temp.is_null() {
            JValue::Null
        } else {
            JValue::Obj(temp)
        }],
    )]);
    if let Err(e) = deleted {
        if e.is_internal() || !e.is_instance_of("java.lang.Exception") {
            return Err(e);
        }
        s.log_thrown(
            &clp.logger(),
            Level::Warn,
            "Failed to delete temp file for testing temp dir",
            &e,
        )?;
    }
    s.release(&[temp])?;
    match pending {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

/// `runTool()`: onStartup and doWork inside try-with-resources whose close logs
/// "Shutting down engine" and runs onShutdown; an exception from close is suppressed by an
/// earlier one.
pub fn runTool(
    s: &mut Session,
    tool: &mut dyn CommandLineProgram,
    clp: &mut Clp,
) -> JResult<ToolResult> {
    let logger = clp.logger();
    let body = (|| {
        s.log(&logger, Level::Info, "Initializing engine")?;
        tool.onStartup(s, clp)?;
        s.log(&logger, Level::Info, "Done initializing engine")?;
        tool.doWork(s, clp)
    })();
    if matches!(&body, Err(e) if e.is_internal()) {
        return body;
    }
    let close = (|| {
        s.log(&logger, Level::Info, "Shutting down engine")?;
        tool.onShutdown(s, clp)
    })();
    match (body, close) {
        (result, Ok(())) => result,
        (Ok(_), Err(e)) => Err(e),
        (Err(primary), Err(suppressed)) => {
            if suppressed.is_internal() {
                return Err(suppressed);
            }
            Err(s.add_suppressed(primary, &suppressed)?)
        }
    }
}

/// `printStartupMessage(ZonedDateTime startDateTime)`; any exception stops it silently.
pub fn printStartupMessage(s: &mut Session, clp: &Clp) -> JResult<()> {
    match startup_message(s, clp) {
        Err(e) if !e.is_internal() && e.is_instance_of("java.lang.Exception") => Ok(()),
        other => other,
    }
}

fn startup_message(s: &mut Session, clp: &Clp) -> JResult<()> {
    let logger = clp.logger();
    let dashes = Utils::dupChar(u16::from(b'-'), 60);
    s.log(&logger, Level::Info, &dashes)?;
    let name = RuntimeUtils::getToolkitName(s, clp.class)?;
    let version = RuntimeUtils::getVersion(s, clp.class)?;
    let mut line = name;
    line.push_str(" v");
    line.push_jstr(&version);
    s.log(&logger, Level::Info, line)?;
    s.log(
        &logger,
        Level::Info,
        format!(
            "For support and documentation go to {}",
            HelpConstants::GATK_MAIN_SITE
        ),
    )?;
    let mut v = s.query(&[
        Query::with(query::SYSTEM_PROPERTY, "user.name"),
        Query::new(query::LOCAL_HOSTNAME),
        Query::with(query::SYSTEM_PROPERTY, "os.name"),
        Query::with(query::SYSTEM_PROPERTY, "os.version"),
        Query::with(query::SYSTEM_PROPERTY, "os.arch"),
        Query::with(query::SYSTEM_PROPERTY, "java.vm.name"),
        Query::with(query::SYSTEM_PROPERTY, "java.runtime.version"),
    ])?;
    let text = |v: &mut Vec<JResult<QValue>>| -> JResult<JStr> {
        Ok(v.remove(0)?.into_str()?.unwrap_or_else(|| JStr::from("null")))
    };
    let user = text(&mut v)?;
    let host = text(&mut v)?;
    let (os_name, os_version, os_arch) = (text(&mut v)?, text(&mut v)?, text(&mut v)?);
    let (vm_name, runtime_version) = (text(&mut v)?, text(&mut v)?);
    let mut line = JStr::from("Executing as ");
    for (sep, part) in [
        ("", &user),
        ("@", &host),
        (" on ", &os_name),
        (" v", &os_version),
        (" ", &os_arch),
    ] {
        line.push_str(sep);
        line.push_jstr(part);
    }
    s.log(&logger, Level::Info, line)?;
    let mut line = JStr::from("Java runtime: ");
    line.push_jstr(&vm_name);
    line.push_str(" v");
    line.push_jstr(&runtime_version);
    s.log(&logger, Level::Info, line)?;
    let date = Utils::getDateTimeForDisplay(s, clp.startDateTime)?;
    s.log(
        &logger,
        Level::Info,
        Text::new().lit("Start Date/Time: ").append(date),
    )?;
    s.log(&logger, Level::Info, &dashes)?;
    s.log(&logger, Level::Info, &dashes)?;

    printLibraryVersions(s, clp)?;
    printSettings(s, clp)
}

fn or_unknown(v: Option<JStr>) -> JStr {
    v.unwrap_or_else(|| JStr::from("unknown"))
}

/// `printLibraryVersions()`.
pub fn printLibraryVersions(s: &mut Session, clp: &Clp) -> JResult<()> {
    if let Some(manifest) = RuntimeUtils::getManifest(s, clp.class)? {
        let logger = clp.logger();
        for (label, key) in [
            ("HTSJDK Version: ", "htsjdk-Version"),
            ("Picard Version: ", "Picard-Version"),
            ("Built for Spark Version: ", "Spark-Version"),
        ] {
            let mut line = JStr::from(label);
            line.push_jstr(&or_unknown(manifest.getValue(key)));
            s.log(&logger, Level::Info, line)?;
        }
    }
    Ok(())
}

/// `printSettings()`.
pub fn printSettings(s: &mut Session, clp: &Clp) -> JResult<()> {
    let logger = clp.logger();
    let defaults = s
        .query(&[Query::new(query::HTSJDK_DEFAULTS)])?
        .remove(0)?
        .into_list()?
        .unwrap_or_default();
    let value = |key: &str| -> JStr {
        defaults
            .chunks(2)
            .find(|kv| kv[0].as_ref().is_some_and(|k| *k == key))
            .and_then(|kv| kv.get(1).cloned().flatten())
            .unwrap_or_else(|| JStr::from("null"))
    };
    if clp.VERBOSITY != "DEBUG" {
        for key in [
            "COMPRESSION_LEVEL",
            "USE_ASYNC_IO_READ_FOR_SAMTOOLS",
            "USE_ASYNC_IO_WRITE_FOR_SAMTOOLS",
            "USE_ASYNC_IO_WRITE_FOR_TRIBBLE",
        ] {
            let mut line = JStr::from(format!("HTSJDK Defaults.{key} : ").as_str());
            line.push_jstr(&value(key));
            s.log(&logger, Level::Info, line)?;
        }
    } else {
        // At DEBUG verbosity, print all the HTSJDK defaults (a sorted map).
        for kv in defaults.chunks(2) {
            let mut line = JStr::from("HTSJDK Defaults.");
            line.push_jstr(kv[0].as_ref().unwrap_or(&JStr::from("null")));
            line.push_str(" : ");
            line.push_jstr(kv.get(1).cloned().flatten().as_ref().unwrap_or(&JStr::from("null")));
            s.log(&logger, Level::Info, line)?;
        }
    }

    // Log the configuration options (ConfigFactory runs in Java).
    s.invoke_effect(&[
        Invocation::call_static(
            "org.broadinstitute.hellbender.utils.config.ConfigFactory",
            "getInstance",
            &[],
            vec![],
        ),
        Invocation::call_on_result(
            0,
            "org.broadinstitute.hellbender.utils.config.ConfigFactory",
            "getGATKConfig",
            &[],
            vec![],
        ),
        Invocation::call_static(
            "org.broadinstitute.hellbender.utils.config.ConfigFactory",
            "logConfigFields",
            &["org.aeonbits.owner.Config", "htsjdk.samtools.util.Log$LogLevel"],
            vec![
                JValue::Result(1),
                JValue::Enum {
                    class: "htsjdk.samtools.util.Log$LogLevel".into(),
                    name: "DEBUG".into(),
                },
            ],
        ),
    ])?;

    let mut v = s.query(&[
        Query::new(query::INTEL_DEFLATER_IN_USE),
        Query::new(query::INTEL_INFLATER_IN_USE),
    ])?;
    let deflater = v.remove(0)?.into_bool()?;
    let inflater = v.remove(0)?.into_bool()?;
    s.log(
        &logger,
        Level::Info,
        if deflater {
            "Deflater: IntelDeflater"
        } else {
            "Deflater: JdkDeflater"
        },
    )?;
    s.log(
        &logger,
        Level::Info,
        if inflater {
            "Inflater: IntelInflater"
        } else {
            "Inflater: JdkInflater"
        },
    )?;

    let reopens = match s.invoke_last(&[
        Invocation::call_static(
            "org.broadinstitute.hellbender.utils.gcs.BucketUtils",
            "getCloudStorageConfiguration",
            &["int", "java.lang.String"],
            vec![JValue::Int(clp.NIO_MAX_REOPENS), JValue::Str("".into())],
        ),
        Invocation::call_on_result(
            0,
            "com.google.cloud.storage.contrib.nio.CloudStorageConfiguration",
            "maxChannelReopens",
            &[],
            vec![],
        ),
    ])? {
        RValue::Int(n) => n,
        other => return Err(Thrown::bug(format!("maxChannelReopens returned {other:?}"))),
    };
    s.log(
        &logger,
        Level::Info,
        format!("GCS max retries/reopens: {reopens}"),
    )?;
    match &clp.NIO_PROJECT_FOR_REQUESTER_PAYS {
        Some(p) if !p.isEmpty() => {
            let mut line = JStr::from("Requester pays: enabled. Billed to: ");
            line.push_jstr(p);
            s.log(&logger, Level::Info, line)
        }
        _ => s.log(&logger, Level::Info, "Requester pays: disabled"),
    }
}

/// `warnOnToolStatus()`, with `getToolStatusWarning(true)`.
pub fn warnOnToolStatus(s: &mut Session, clp: &Clp) -> JResult<()> {
    const KNRM: &str = "\u{1b}[0m";
    const BOLDRED: &str = "\u{1b}[1m\u{1b}[31m";
    let border = Utils::dupChar(u16::from(b'!'), 60).to_string_lossy();
    let what = if clp.beta {
        "is a BETA tool and is not yet ready for use in production"
    } else if clp.experimental {
        "is an EXPERIMENTAL tool and should not be used for production"
    } else {
        return Ok(());
    };
    let message = format!(
        "\n\n{BOLDRED}   {border}\n\n   Warning: {} {what}\n\n   {border}{KNRM}\n\n",
        clp.simple_name()
    );
    s.log(&clp.logger(), Level::Warn, message)
}
