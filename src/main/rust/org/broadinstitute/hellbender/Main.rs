//! upstream: src/main/java/org/broadinstitute/hellbender/Main.java @ 0cde69e
//! status: partial
//! omitted: the class scan, printUsage, getUnknownCommandMessage,
//!   getSuggestedAlternateCommand, getDisplaySummaryForTool and getDisplayNameForToolClass
//!   (no arguments, `-h`/`--help` as the first argument, unknown commands and Picard tools
//!   run stock, so the native route never reaches them); the PicardCommandLineProgramExecutor
//!   wrapping (Picard tools run stock)
//!
//! `mainEntry` maps exceptions to exit statuses exactly as stock does. The registered command
//! is looked up in the native registry instead of a class scan; for a registered command the
//! scan's only effect is time.

use crate::java::lang::JStr::JStr;
use crate::org::broadinstitute::hellbender::cmdline::CommandLineProgram::{
    self as CLP, Clp, CommandLineProgram, ToolResult,
};
use crate::org::broadinstitute::hellbender::cmdline::StandardArgumentDefinitions;
use crate::org::broadinstitute::hellbender::utils::Utils;
use crate::org::broadinstitute::hellbender::utils::runtime::RuntimeUtils;
use crate::rugatk::boundary::effects::Text;
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{JResult, Thrown, jdk};
use crate::rugatk::registry;
use crate::rugatk::spi::args::ArgumentService;
use crate::rugatk::spi::runtime::{Invocation, Query, RValue, RuntimeService, Stream, query};

pub const CLASS_NAME: &str = "org.broadinstitute.hellbender.Main";

const COMMANDLINE_EXCEPTION_EXIT_VALUE: i32 = 1;
pub const USER_EXCEPTION_EXIT_VALUE: i32 = 2;
pub const PICARD_TOOL_EXCEPTION: i32 = 4;
const ANY_OTHER_EXCEPTION_EXIT_VALUE: i32 = 3;
const OUT_OF_MEMORY_EXIT_VALUE: i32 = 137;
const STACK_TRACE_ON_USER_EXCEPTION_PROPERTY: &str = "GATK_STACKTRACE_ON_USER_EXCEPTION";

const COMMAND_LINE_EXCEPTION: &str = "org.broadinstitute.barclay.argparser.CommandLineException";
const PICARD_NON_ZERO_EXIT_EXCEPTION: &str =
    "org.broadinstitute.hellbender.exceptions.PicardNonZeroExitException";
const USER_EXCEPTION: &str = "org.broadinstitute.hellbender.exceptions.UserException";
const STORAGE_EXCEPTION: &str = "com.google.cloud.storage.StorageException";

/// How `main` ends.
#[derive(Debug)]
pub enum MainExit {
    /// `main` returns normally: exit status 0.
    Return,
    /// `System.exit(status)`.
    Exit(i32),
    /// The throwable escapes `main`; the JVM prints it and exits with status 1.
    Escape(Thrown),
}

/// A command ready to run: the base-class fields and the port's overrides.
pub struct Program {
    pub clp: Clp,
    pub port: Box<dyn CommandLineProgram>,
}

/// Main's static initializer: `Utils.forceJVMLocaleToUSEnglish()` (which first initialises
/// `Utils`), then `picard.useLegacyParser=false`.
pub fn clinit(s: &mut Session) -> JResult<()> {
    Utils::forceJVMLocaleToUSEnglish(s)?;
    s.set_property("picard.useLegacyParser", Some(&JStr::from("false")))
}

/// `mainEntry(String[] args)`. `Err` only for RuGATK internal errors.
pub fn mainEntry(s: &mut Session, args: &[JStr]) -> JResult<MainExit> {
    let mut program: Option<Program> = None;
    let body = run_main(s, args, &mut program).and_then(|()| s.flush());
    match body {
        Ok(()) => Ok(MainExit::Return),
        Err(e) => {
            let exit = handle_exception(s, e, program.as_ref())?;
            match s.flush() {
                Ok(()) => Ok(exit),
                // An exception thrown inside a catch block escapes main.
                Err(e) if !e.is_internal() => Ok(MainExit::Escape(e)),
                Err(e) => Err(e),
            }
        }
    }
}

fn run_main(s: &mut Session, args: &[JStr], program: &mut Option<Program>) -> JResult<()> {
    *program = setupConfigAndExtractProgram(s, args)?;
    let result = runCommandLineProgram(s, program.as_mut(), args)?;
    handleResult(s, result)
}

fn handle_exception(s: &mut Session, e: Thrown, program: Option<&Program>) -> JResult<MainExit> {
    if e.is_internal() {
        return Err(e);
    }
    if e.is_instance_of(COMMAND_LINE_EXCEPTION) {
        if let Some(p) = program {
            let usage = s.usage(p.clp.tool)?;
            s.println(Stream::Err, usage)?;
        }
        handleUserException(s, &e)?;
        return Ok(MainExit::Exit(COMMANDLINE_EXCEPTION_EXIT_VALUE));
    }
    if e.is_instance_of(PICARD_NON_ZERO_EXIT_EXCEPTION) {
        let h = s.materialize(&e)?;
        let code = s
            .invoke_last(&[Invocation::call_on(
                h,
                PICARD_NON_ZERO_EXIT_EXCEPTION,
                "getToolReturnCode",
                &[],
                vec![],
            )])?
            .int()?;
        handleResult(s, Some(Text::from(code.to_string())))?;
        return Ok(MainExit::Exit(PICARD_TOOL_EXCEPTION));
    }
    if e.is_instance_of(USER_EXCEPTION) {
        handleUserException(s, &e)?;
        return Ok(MainExit::Exit(USER_EXCEPTION_EXIT_VALUE));
    }
    if e.is_instance_of(STORAGE_EXCEPTION) {
        handleStorageException(s, &e)?;
        return Ok(MainExit::Exit(ANY_OTHER_EXCEPTION_EXIT_VALUE));
    }
    if e.is_instance_of(jdk::OUT_OF_MEMORY_ERROR) {
        s.print_stack_trace(Stream::Err, &e)?;
        return Ok(MainExit::Exit(OUT_OF_MEMORY_EXIT_VALUE));
    }
    if e.is_instance_of(jdk::EXCEPTION) {
        s.print_stack_trace(Stream::Err, &e)?;
        return Ok(MainExit::Exit(ANY_OTHER_EXCEPTION_EXIT_VALUE));
    }
    Ok(MainExit::Escape(e))
}

/// `printDecoratedExceptionMessage(PrintStream ps, Exception e, String prefix)`.
fn printDecoratedExceptionMessage(
    s: &mut Session,
    ps: Stream,
    e: &Thrown,
    prefix: &str,
) -> JResult<()> {
    let stars = "***********************************************************************";
    s.println(ps, stars)?;
    s.newline(ps)?;
    let mut line = JStr::from(prefix);
    line.push_jstr(&e.get_message().unwrap_or_else(|| JStr::from("null")));
    s.println(ps, line)?;
    s.newline(ps)?;
    s.println(ps, stars)
}

/// `handleResult(Object result)`.
fn handleResult(s: &mut Session, result: ToolResult) -> JResult<()> {
    if let Some(r) = result {
        s.println(Stream::Out, Text::new().lit("Tool returned:\n").append(r))?;
    }
    Ok(())
}

/// `handleUserException(Exception e)`.
fn handleUserException(s: &mut Session, e: &Thrown) -> JResult<()> {
    printDecoratedExceptionMessage(s, Stream::Err, e, "A USER ERROR has occurred: ")?;
    if printStackTraceOnUserExceptions(s)? {
        s.print_stack_trace(Stream::Err, e)
    } else {
        s.println(
            Stream::Err,
            format!(
                "Set the system property {STACK_TRACE_ON_USER_EXCEPTION_PROPERTY} (--java-options '-D{STACK_TRACE_ON_USER_EXCEPTION_PROPERTY}=true') to print the stack trace."
            ),
        )
    }
}

/// `handleStorageException(StorageException exception)`.
fn handleStorageException(s: &mut Session, e: &Thrown) -> JResult<()> {
    let h = s.materialize(e)?;
    let call = |m: &str| Invocation::call_on(h, STORAGE_EXCEPTION, m, &[], vec![]);
    let values = s.invoke(&[
        call("getCode"),
        call("getMessage"),
        call("getReason"),
        call("getLocation"),
        call("isRetryable"),
    ])?;
    let mut text = Vec::new();
    for v in values {
        text.push(match v? {
            RValue::Null => JStr::from("null"),
            RValue::Str(s) => s,
            RValue::Int(i) => JStr::from(i.to_string()),
            RValue::Bool(b) => JStr::from(if b { "true" } else { "false" }),
            other => return Err(Thrown::bug(format!("StorageException getter returned {other:?}"))),
        });
    }
    for (label, value) in ["code:      ", "message:   ", "reason:    ", "location:  ", "retryable: "]
        .into_iter()
        .zip(&text)
    {
        let mut line = JStr::from(label);
        line.push_jstr(value);
        s.println(Stream::Err, line)?;
    }
    s.print_stack_trace(Stream::Err, e)
}

/// `printStackTraceOnUserExceptions()`.
fn printStackTraceOnUserExceptions(s: &mut Session) -> JResult<bool> {
    let mut v = s.query(&[
        Query::with(query::ENV, STACK_TRACE_ON_USER_EXCEPTION_PROPERTY),
        Query::with(query::SYSTEM_PROPERTY, STACK_TRACE_ON_USER_EXCEPTION_PROPERTY),
    ])?;
    let env = v.remove(0)?.into_str()?;
    let property = v.remove(0)?.into_str()?;
    // "true".equals(System.getenv(..)) || Boolean.getBoolean(..)
    Ok(env.is_some_and(|e| e == "true")
        || property.is_some_and(|p| p.to_string_lossy().eq_ignore_ascii_case("true")))
}

/// `setupConfigAndExtractProgram(...)`: the configuration first, then the command.
fn setupConfigAndExtractProgram(s: &mut Session, args: &[JStr]) -> JResult<Option<Program>> {
    let option = format!("--{}", StandardArgumentDefinitions::GATK_CONFIG_FILE_OPTION);
    s.config_init(args, &option)?;
    extractCommandLineProgram(s, args)
}

/// `extractCommandLineProgram(...)` for a registered command.
fn extractCommandLineProgram(s: &mut Session, args: &[JStr]) -> JResult<Option<Program>> {
    // Get the set of classes that are our command line programs. The scan loads every
    // command class, as stock does, before the arguments are looked at.
    let simpleNameToClass = s.scan(&getPackageList())?;
    let first = args.first().map(JStr::to_string_lossy);
    match first.as_deref() {
        None | Some("-h") | Some("--help") => {
            return Err(Thrown::unsupported(
                "the program list (gatk runs stock for no arguments and --help)",
            ));
        }
        _ => {}
    }
    if args.iter().any(|a| *a == "-version" || *a == "--version") {
        printVersionInfo(s)?;
        return Ok(None);
    }
    let name = first.unwrap_or_default();
    let Some(scanned) = simpleNameToClass.iter().find(|p| p.simple_name == name.as_str()) else {
        return Err(Thrown::unsupported(format!(
            "{name} is not a command (gatk runs unknown commands stock)"
        )));
    };
    if scanned.picard {
        return Err(Thrown::unsupported(format!(
            "{name} is a Picard program (gatk runs Picard programs stock)"
        )));
    }
    let tool = registry::find(&name)
        .ok_or_else(|| Thrown::unsupported(format!("{name} has no native implementation")))?;
    if scanned.class != tool.class {
        return Err(Thrown::bug(format!(
            "{name} is {} in the pinned jar but registered as {}",
            scanned.class, tool.class
        )));
    }
    let instance = match s.instantiate(tool.class) {
        Ok(i) => i,
        Err(e)
            if [
                "java.lang.InstantiationException",
                "java.lang.IllegalAccessException",
                "java.lang.NoSuchMethodException",
                "java.lang.reflect.InvocationTargetException",
            ]
            .iter()
            .any(|c| e.is_instance_of(c)) =>
        {
            // throw new RuntimeException(e)
            let message = e.to_java_string();
            return Err(Thrown::with_cause(
                &jdk::RuntimeException,
                Some(message),
                Some(e),
            ));
        }
        Err(e) => return Err(e),
    };
    Ok(Some(Program {
        clp: Clp::new(
            tool.class,
            instance.handle,
            instance.beta,
            instance.experimental,
        ),
        port: (tool.main)(),
    }))
}

/// `getPackageList()`.
fn getPackageList() -> Vec<&'static str> {
    vec!["org.broadinstitute.hellbender", "picard"]
}

/// `runCommandLineProgram(CommandLineProgram program, String[] rawArgs)`.
fn runCommandLineProgram(
    s: &mut Session,
    program: Option<&mut Program>,
    args: &[JStr],
) -> JResult<ToolResult> {
    let Some(p) = program else {
        return Ok(None);
    };
    CLP::instanceMain(s, p.port.as_mut(), &mut p.clp, &args[1..])
}

/// `printVersionInfo(PrintStream out)`.
fn printVersionInfo(s: &mut Session) -> JResult<()> {
    let name = RuntimeUtils::getToolkitName(s, CLASS_NAME)?;
    let version = RuntimeUtils::getVersion(s, CLASS_NAME)?;
    let mut line = name;
    line.push_str(" v");
    line.push_jstr(&version);
    s.println(Stream::Out, line)?;
    if let Some(manifest) = RuntimeUtils::getManifest(s, CLASS_NAME)? {
        for (label, key) in [
            ("HTSJDK Version: ", "htsjdk-Version"),
            ("Picard Version: ", "Picard-Version"),
        ] {
            let mut line = JStr::from(label);
            line.push_jstr(
                &manifest
                    .getValue(key)
                    .unwrap_or_else(|| JStr::from("unknown")),
            );
            s.println(Stream::Out, line)?;
        }
    }
    Ok(())
}
