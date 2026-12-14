//! Service family 0: runtime. Handshake, value queries, reflective calls, the effect log
//! replay, prints and formatting on real Java streams, log4j logging, exceptions, JVM-global
//! state and read-ahead output capture. Java side: `svc/Service0.java`.
//!
//! Ops (frozen numbers):
//!
//! | op | name | request | response |
//! |---|---|---|---|
//! | 0 | RESUME | empty | the response kept after a TooSmall status |
//! | 1 | HELLO | I32 [protocol] | tag = protocol; STR argv; I32 families present |
//! | 2 | QUERY | I32 kinds, STR arg1, STR arg2 | see [`QValue`] |
//! | 3 | REPLAY | an effect log | OK, or a token with tag = failing effect index |
//! | 4 | INVOKE | an effect log holding one INVOKE effect | see [`RValue`] |
//! | 5 | CAPTURE_BEGIN | empty | empty |
//! | 6 | CAPTURE_END | empty | I64 ordinals, I32 streams, BYTES chunks |
//! | 7 | ECHO | any message | the same message, decoded and re-encoded by Java |
//! | 8 | MATERIALIZE | an effect log holding one PRINT_STACK_TRACE-shaped chain | HANDLE [throwable] |
//!
//! Effects of family 0 are listed in [`effect`].

use crate::java::lang::JStr::JStr;
use crate::rugatk::boundary::effects::{EffectKind, EffectLog, EffectWriter, JValue, Text};
use crate::rugatk::boundary::session::Session;
use crate::rugatk::boundary::throwable::{
    JResult, JavaThrowable, Thrown, decode_token, decode_token_table,
};
use crate::rugatk::boundary::wire::{Handle, Msg, MsgWriter, StrColumn, WireError};

/// Boundary protocol version, checked at HELLO.
pub const PROTOCOL: i32 = 1;

/// Service family numbers (frozen at G1).
pub mod family {
    pub const RUNTIME: u16 = 0;
    pub const ARGUMENTS: u16 = 1;
    pub const READS: u16 = 2;
    pub const FEATURES: u16 = 3;
    pub const FUNCTIONS: u16 = 4;
    pub const REFERENCE: u16 = 5;
    /// Reserved for test services (never in the boot jar).
    pub const TEST: u16 = 15;
}

/// Ops of family 0.
pub mod op {
    pub const RESUME: u32 = 0;
    pub const HELLO: u32 = 1;
    pub const QUERY: u32 = 2;
    pub const REPLAY: u32 = 3;
    pub const INVOKE: u32 = 4;
    pub const CAPTURE_BEGIN: u32 = 5;
    pub const CAPTURE_END: u32 = 6;
    pub const ECHO: u32 = 7;
    pub const MATERIALIZE: u32 = 8;
}

/// Effects of family 0 (operands in order).
pub mod effect {
    use crate::rugatk::boundary::effects::EffectKind;
    const fn k(code: u16) -> EffectKind {
        EffectKind::new(0, code)
    }
    /// stream; text → `ps.print(text)`.
    pub const PRINT: EffectKind = k(1);
    /// stream; text → `ps.println(text)`.
    pub const PRINTLN: EffectKind = k(2);
    /// stream → `ps.println()`.
    pub const NEWLINE: EffectKind = k(3);
    /// stream; bytes → `ps.write(bytes, 0, n)` (replays captured third-party output).
    pub const WRITE: EffectKind = k(4);
    /// stream → `ps.flush()`.
    pub const FLUSH: EffectKind = k(5);
    /// logger id; level; mode; then by mode: 0 text → `logger.log(level, text)`;
    /// 1 text, chain → `logger.log(level, text, throwable)`; 2 chain →
    /// `logger.log(level, (Object) throwable)` (the throwable is the message object).
    pub const LOG: EffectKind = k(6);
    /// id; name → `loggers[id] = LogManager.getLogger(name)`.
    pub const DEFINE_LOGGER: EffectKind = k(7);
    /// stream; chain → `throwable.printStackTrace(ps)`.
    pub const PRINT_STACK_TRACE: EffectKind = k(8);
    /// n; n handles → release.
    pub const RELEASE: EffectKind = k(9);
    /// key; value or null → `System.setProperty` / `System.clearProperty`.
    pub const SET_PROPERTY: EffectKind = k(10);
    /// language; country; variant → `Locale.setDefault(new Locale(...))`.
    pub const SET_DEFAULT_LOCALE: EffectKind = k(11);
    /// class name → `Class.forName(name, true, loader)` (runs its static initializer).
    pub const INIT_CLASS: EffectKind = k(12);
    /// htsjdk level; log4j level; java.util.logging level; minlog level; logger-config name.
    pub const SET_LOG_LEVELS: EffectKind = k(13);
    /// a call vector (see [`super::Invocation`]); results are discarded.
    pub const INVOKE: EffectKind = k(14);
    /// class name → `Class.forName(name, false, systemLoader).getMethod("main", String[].class)`:
    /// what the java launcher does with the main class before `main` runs. Loading and
    /// linking stock `Main` loads the classes its verification needs, which fixes JVM-internal
    /// state that stock output depends on (for example the order of reflected methods that
    /// `ConfigFactory.logConfigFields` prints).
    pub const LOAD_MAIN_CLASS: EffectKind = k(15);
}

/// Query kinds (frozen).
pub mod query {
    /// arg1 = name → `System.getProperty(name)`.
    pub const SYSTEM_PROPERTY: i32 = 1;
    /// arg1 = name → `System.getenv(name)`.
    pub const ENV: i32 = 2;
    /// `InetAddress.getLocalHost().getHostName()` (may throw).
    pub const LOCAL_HOSTNAME: i32 = 3;
    /// arg1 = class → `getPackage().getImplementationTitle()`.
    pub const PACKAGE_IMPLEMENTATION_TITLE: i32 = 4;
    /// arg1 = class → `getPackage().getImplementationVersion()`.
    pub const PACKAGE_IMPLEMENTATION_VERSION: i32 = 5;
    /// arg1 = class → `getPackage().getName()`.
    pub const PACKAGE_NAME: i32 = 6;
    /// arg1 = class, arg2 = resource → `Class.getResource(resource).toString()` or null.
    pub const CLASS_RESOURCE: i32 = 7;
    /// arg1 = URL → main attributes of `new Manifest(new URL(url).openStream())` as a
    /// key/value list (may throw).
    pub const MANIFEST_MAIN_ATTRIBUTES: i32 = 8;
    /// arg1 = class, arg2 = field → value of a static field.
    pub const STATIC_FIELD: i32 = 9;
    /// `htsjdk.samtools.Defaults.allDefaults()` as a key/`String.valueOf(value)` list.
    pub const HTSJDK_DEFAULTS: i32 = 10;
    /// Whether BlockCompressedOutputStream's default deflater factory is an
    /// IntelDeflaterFactory that is using the Intel deflater.
    pub const INTEL_DEFLATER_IN_USE: i32 = 11;
    /// The same for BlockGunzipper's inflater factory.
    pub const INTEL_INFLATER_IN_USE: i32 = 12;
    /// arg1 = path → SHA-256 of the file as lowercase hex (may throw).
    pub const SHA256_FILE: i32 = 13;
    /// `Runtime.getRuntime().totalMemory()`.
    pub const RUNTIME_TOTAL_MEMORY: i32 = 14;
    /// `Runtime.getRuntime().maxMemory()`.
    pub const RUNTIME_MAX_MEMORY: i32 = 15;
    /// Number of live handles in the JVM's table.
    pub const LIVE_HANDLES: i32 = 16;
    /// arg1 = class → absolute path of the jar or directory it was loaded from.
    pub const CODE_SOURCE: i32 = 17;
    /// Number of `Boundary.call` invocations Java has received.
    pub const BOUNDARY_CALLS: i32 = 18;
}

/// Stream operand of print effects.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stream {
    /// `System.out`, read at replay time.
    Out,
    /// `System.err`, read at replay time.
    Err,
    /// A retained `PrintStream`.
    Handle(Handle),
}

impl Stream {
    pub fn id(self) -> i32 {
        match self {
            Stream::Out => 1,
            Stream::Err => 2,
            Stream::Handle(h) => h.0,
        }
    }
}

/// log4j levels (operand values are frozen).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    Fatal = 1,
    Error = 2,
    Warn = 3,
    Info = 4,
    Debug = 5,
    Trace = 6,
}

/// Levels for [`effect::SET_LOG_LEVELS`], by their names in each framework.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LogLevels {
    /// `htsjdk.samtools.util.Log.LogLevel` constant.
    pub htsjdk: String,
    /// `org.apache.logging.log4j.Level` name.
    pub log4j: String,
    /// `java.util.logging.Level` name.
    pub jul: String,
    /// `com.esotericsoftware.minlog.Log` setter: `DEBUG`, `INFO`, `WARN` or `ERROR`.
    pub minlog: String,
    /// The log4j logger whose `LoggerConfig` receives the level.
    pub logger_config: String,
}

/// Handshake result.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Hello {
    pub protocol: i32,
    /// The command line after the Boot class name: the tool name and its arguments.
    pub argv: Vec<JStr>,
    /// Families whose `Service<N>` class was found.
    pub families: Vec<i32>,
}

/// One value query.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Query {
    pub kind: i32,
    pub arg1: Option<JStr>,
    pub arg2: Option<JStr>,
}

impl Query {
    pub fn new(kind: i32) -> Query {
        Query {
            kind,
            arg1: None,
            arg2: None,
        }
    }

    pub fn with(kind: i32, arg1: &str) -> Query {
        Query {
            kind,
            arg1: Some(arg1.into()),
            arg2: None,
        }
    }

    pub fn with2(kind: i32, arg1: &str, arg2: &str) -> Query {
        Query {
            kind,
            arg1: Some(arg1.into()),
            arg2: Some(arg2.into()),
        }
    }
}

/// A query result.
#[derive(Clone, Debug, PartialEq)]
pub enum QValue {
    Null,
    Str(JStr),
    Long(i64),
    Bool(bool),
    Double(f64),
    List(Vec<Option<JStr>>),
    Obj(Handle),
}

impl QValue {
    /// The string value, `None` for null; other kinds are a bug.
    pub fn into_str(self) -> JResult<Option<JStr>> {
        match self {
            QValue::Null => Ok(None),
            QValue::Str(s) => Ok(Some(s)),
            other => Err(Thrown::bug(format!("expected a string, got {other:?}"))),
        }
    }

    pub fn into_long(self) -> JResult<i64> {
        match self {
            QValue::Long(v) => Ok(v),
            other => Err(Thrown::bug(format!("expected a long, got {other:?}"))),
        }
    }

    pub fn into_bool(self) -> JResult<bool> {
        match self {
            QValue::Bool(v) => Ok(v),
            other => Err(Thrown::bug(format!("expected a boolean, got {other:?}"))),
        }
    }

    pub fn into_list(self) -> JResult<Option<Vec<Option<JStr>>>> {
        match self {
            QValue::Null => Ok(None),
            QValue::List(v) => Ok(Some(v)),
            other => Err(Thrown::bug(format!("expected a list, got {other:?}"))),
        }
    }
}

/// One reflective call: a static method (`receiver` null), an instance method, or a
/// constructor (`method` = `<init>`). Parameter types are Java type names such as `int`,
/// `java.lang.String` or `java.lang.String[]`; they select the overload exactly.
#[derive(Clone, Debug, PartialEq)]
pub struct Invocation {
    pub class: JStr,
    pub method: JStr,
    pub params: Vec<JStr>,
    pub receiver: Handle,
    pub args: Vec<JValue>,
}

impl Invocation {
    pub fn call_static(class: &str, method: &str, params: &[&str], args: Vec<JValue>) -> Self {
        Invocation {
            class: class.into(),
            method: method.into(),
            params: params.iter().map(|p| JStr::from(*p)).collect(),
            receiver: Handle::NULL,
            args,
        }
    }

    pub fn construct(class: &str, params: &[&str], args: Vec<JValue>) -> Self {
        Invocation::call_static(class, "<init>", params, args)
    }

    /// An instance method on a retained object.
    pub fn call_on(receiver: Handle, class: &str, method: &str, params: &[&str], args: Vec<JValue>) -> Self {
        Invocation {
            class: class.into(),
            method: method.into(),
            params: params.iter().map(|p| JStr::from(*p)).collect(),
            receiver,
            args,
        }
    }

    /// An instance method on the result of an earlier call in the same vector. Encoded with
    /// receiver handle -1 and the receiver as the first argument, `JValue::Result(result)`.
    pub fn call_on_result(result: i32, class: &str, method: &str, params: &[&str], mut args: Vec<JValue>) -> Self {
        args.insert(0, JValue::Result(result));
        Invocation {
            class: class.into(),
            method: method.into(),
            params: params.iter().map(|p| JStr::from(*p)).collect(),
            receiver: Handle(-1),
            args,
        }
    }
}

/// The result of one reflective call.
#[derive(Clone, Debug, PartialEq)]
pub enum RValue {
    /// `void`, or a null reference.
    Null,
    Bool(bool),
    Byte(i8),
    Short(i16),
    Char(u16),
    Int(i32),
    Long(i64),
    Float(f32),
    Double(f64),
    Str(JStr),
    /// Any other object, retained.
    Obj { handle: Handle, class: JStr },
    /// Not run, because an earlier call of the vector threw.
    NotRun,
}

impl RValue {
    pub fn handle(&self) -> JResult<Handle> {
        match self {
            RValue::Obj { handle, .. } => Ok(*handle),
            other => Err(Thrown::bug(format!("expected an object, got {other:?}"))),
        }
    }

    pub fn long(&self) -> JResult<i64> {
        match self {
            RValue::Long(v) => Ok(*v),
            RValue::Int(v) => Ok(i64::from(*v)),
            other => Err(Thrown::bug(format!("expected an integer, got {other:?}"))),
        }
    }

    pub fn int(&self) -> JResult<i32> {
        match self {
            RValue::Int(v) => Ok(*v),
            other => Err(Thrown::bug(format!("expected an int, got {other:?}"))),
        }
    }

    pub fn bool(&self) -> JResult<bool> {
        match self {
            RValue::Bool(v) => Ok(*v),
            other => Err(Thrown::bug(format!("expected a boolean, got {other:?}"))),
        }
    }
}

/// Output captured from third-party code, by record ordinal (see `Capture.java`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CapturedOutput {
    /// (ordinal, stream id 1 = out or 2 = err, bytes), in the order written.
    pub chunks: Vec<(i64, i32, Vec<u8>)>,
    next: usize,
}

impl CapturedOutput {
    /// Decodes the three standard sections starting at `first`: I64 ordinals, I32 streams,
    /// BYTES chunks.
    pub fn decode(msg: &Msg<'_>, first: usize) -> Result<CapturedOutput, WireError> {
        let ords = msg.i64s(first)?;
        let streams = msg.i32s(first + 1)?;
        let bytes = msg.bytes_col(first + 2)?;
        if ords.len() != streams.len() || ords.len() != bytes.len() {
            return Err(WireError("captured output columns differ in length".into()));
        }
        Ok(CapturedOutput {
            chunks: (0..ords.len())
                .map(|i| (ords.get(i), streams.get(i), bytes.get(i).to_vec()))
                .collect(),
            next: 0,
        })
    }

    /// Replays, as WRITE effects in capture order, every chunk captured at or before
    /// `ordinal` that has not been replayed yet.
    pub fn replay_through(&mut self, s: &mut Session, ordinal: i64) -> JResult<()> {
        while let Some((ord, stream, bytes)) = self.chunks.get(self.next) {
            if *ord > ordinal {
                break;
            }
            let (stream, bytes) = (*stream, bytes.clone());
            self.next += 1;
            s.emit(effect::WRITE, |w| {
                w.int(stream).bytes(&bytes);
            })?;
        }
        Ok(())
    }

    /// Replays everything left.
    pub fn replay_rest(&mut self, s: &mut Session) -> JResult<()> {
        self.replay_through(s, i64::MAX)
    }

    pub fn remaining(&self) -> usize {
        self.chunks.len() - self.next
    }
}

fn write_chain(w: &mut EffectWriter<'_>, thrown: &Thrown) {
    // Rust links up to the first Java link; Java prints the rest of a Java chain itself.
    let mut links: Vec<&Thrown> = Vec::new();
    let mut cur = Some(thrown);
    while let Some(t) = cur {
        links.push(t);
        cur = match t {
            Thrown::Rust(r) => r.cause.as_ref(),
            _ => None,
        };
    }
    w.int(links.len() as i32);
    for t in links {
        match t {
            Thrown::Java(j) => {
                w.int(1).handle(j.handle);
            }
            _ => {
                w.int(0)
                    .str(&t.class_name())
                    .str_opt(t.get_message().as_ref())
                    .str(&t.to_java_string());
            }
        }
    }
}

/// Strict mode: a stack trace that would show frames stock never prints is unsupported.
pub fn refuse_rust_frames(thrown: &Thrown) -> JResult<()> {
    if thrown.has_rust_frames() {
        return Err(Thrown::unsupported(format!(
            "printing the stack trace of {}, thrown by ported code (its Java frames would not be stock's)",
            thrown.class_name()
        )));
    }
    Ok(())
}

/// The same exception as a Java token on the materialised object, keeping its Rust-side
/// class, superclasses, message and cause chain.
pub fn java_backed(t: &Thrown, handle: Handle) -> Thrown {
    fn link(t: &Thrown, handle: Handle) -> JavaThrowable {
        match t {
            Thrown::Java(j) => (**j).clone(),
            Thrown::Rust(r) => JavaThrowable {
                class: JStr::from(r.class.name),
                message: r.message.clone(),
                to_string: t.to_java_string(),
                supers: r.class.supers.iter().map(|s| JStr::from(*s)).collect(),
                handle,
                stand_in: true,
                cause: r.cause.as_ref().map(|c| Box::new(link(c, Handle::NULL))),
            },
            Thrown::Internal(_) => JavaThrowable {
                class: t.class_name(),
                message: t.get_message(),
                to_string: t.to_java_string(),
                supers: Vec::new(),
                handle,
                stand_in: true,
                cause: None,
            },
        }
    }
    match t {
        Thrown::Java(_) => t.clone(),
        _ => Thrown::Java(Box::new(link(t, handle))),
    }
}

fn write_invocations(w: &mut EffectWriter<'_>, calls: &[Invocation]) {
    w.int(calls.len() as i32);
    for c in calls {
        w.str(&c.class).str(&c.method).int(c.params.len() as i32);
        for p in &c.params {
            w.str(p);
        }
        w.handle(c.receiver).int(c.args.len() as i32);
        for a in &c.args {
            w.value(a);
        }
    }
}

fn single_effect(kind: EffectKind, f: impl FnOnce(&mut EffectWriter<'_>)) -> EffectLog {
    let mut log = EffectLog::new();
    {
        let mut w = log.push(kind);
        f(&mut w);
    }
    log
}

/// Family 0 as seen by ported code.
pub trait RuntimeService {
    /// The handshake: protocol check, the command line, the families present.
    fn hello(&mut self) -> JResult<Hello>;
    /// Evaluates value queries in one call; each item is a value or the exception it threw.
    fn query(&mut self, items: &[Query]) -> JResult<Vec<JResult<QValue>>>;
    /// Runs reflective calls in order in one call; stops at the first exception.
    fn invoke(&mut self, calls: &[Invocation]) -> JResult<Vec<JResult<RValue>>>;
    /// Runs reflective calls and returns the last result, or the first exception. Object
    /// handles of the other results are released.
    fn invoke_last(&mut self, calls: &[Invocation]) -> JResult<RValue>;
    /// Runs reflective calls as an effect (results discarded; errors surface at the flush).
    fn invoke_effect(&mut self, calls: &[Invocation]) -> JResult<()>;
    fn print(&mut self, stream: Stream, text: impl Into<Text>) -> JResult<()>;
    fn println(&mut self, stream: Stream, text: impl Into<Text>) -> JResult<()>;
    fn newline(&mut self, stream: Stream) -> JResult<()>;
    fn write_bytes(&mut self, stream: Stream, bytes: &[u8]) -> JResult<()>;
    fn flush_stream(&mut self, stream: Stream) -> JResult<()>;
    /// `LogManager.getLogger(logger).log(level, text)`.
    fn log(&mut self, logger: &str, level: Level, text: impl Into<Text>) -> JResult<()>;
    /// `LogManager.getLogger(logger).log(level, text, throwable)`.
    fn log_thrown(&mut self, logger: &str, level: Level, text: impl Into<Text>, thrown: &Thrown) -> JResult<()>;
    /// `LogManager.getLogger(logger).log(level, (Object) throwable)`, as `logger.debug(e)`.
    fn log_object_thrown(&mut self, logger: &str, level: Level, thrown: &Thrown) -> JResult<()>;
    /// `primary.addSuppressed(suppressed)` (try-with-resources); returns the primary, now
    /// backed by a Java object that carries the suppressed exception.
    fn add_suppressed(&mut self, primary: Thrown, suppressed: &Thrown) -> JResult<Thrown>;
    /// `throwable.printStackTrace(stream)`, for Java tokens and Rust-thrown exceptions alike.
    fn print_stack_trace(&mut self, stream: Stream, thrown: &Thrown) -> JResult<()>;
    /// A Java object for `thrown` (the token's own throwable, or a stand-in chain).
    fn materialize(&mut self, thrown: &Thrown) -> JResult<Handle>;
    fn set_property(&mut self, key: &str, value: Option<&JStr>) -> JResult<()>;
    fn set_default_locale(&mut self, language: &str, country: &str, variant: &str) -> JResult<()>;
    fn init_class(&mut self, class: &str) -> JResult<()>;
    /// [`effect::LOAD_MAIN_CLASS`].
    fn load_main_class(&mut self, class: &str) -> JResult<()>;
    fn set_log_levels(&mut self, levels: &LogLevels) -> JResult<()>;
    /// Starts capturing third-party output (System.out/err, htsjdk Log, log4j console).
    fn capture_begin(&mut self) -> JResult<()>;
    /// Stops capturing and returns what was written.
    fn capture_end(&mut self) -> JResult<CapturedOutput>;
}

fn decode_query(msg: &Msg<'_>) -> JResult<Vec<JResult<QValue>>> {
    let tags = msg.i8s(0)?;
    let longs = msg.i64s(1)?;
    let strs = msg.strs(2)?;
    let list_off = msg.i32s(3)?;
    let list = msg.strs(4)?;
    let token_row = msg.i32s(5)?;
    let tokens = msg.nested(6)?;
    let mut out = Vec::with_capacity(tags.len());
    for i in 0..tags.len() {
        out.push(match tags.get(i) {
            0 => Ok(QValue::Null),
            1 => Ok(QValue::Str(strs.jstr(i).unwrap_or_default())),
            2 => Ok(QValue::Long(longs.get(i))),
            3 => Ok(QValue::Bool(longs.get(i) != 0)),
            4 => Ok(QValue::Double(f64::from_bits(longs.get(i) as u64))),
            5 => {
                let (a, b) = (list_off.get(i) as usize, list_off.get(i + 1) as usize);
                Ok(QValue::List((a..b).map(|k| list.jstr(k)).collect()))
            }
            6 => Ok(QValue::Obj(Handle(longs.get(i) as i32))),
            7 => Err(decode_token(&tokens, token_row.get(i) as usize)?),
            t => return Err(Thrown::bug(format!("query result tag {t}"))),
        });
    }
    Ok(out)
}

fn decode_invoke(msg: &Msg<'_>) -> JResult<Vec<JResult<RValue>>> {
    let tags = msg.i8s(0)?;
    let longs = msg.i64s(1)?;
    let strs = msg.strs(2)?;
    let classes = msg.strs(3)?;
    let token_row = msg.i32s(4)?;
    let tokens = msg.nested(5)?;
    let rows = if tokens.is_empty() {
        Vec::new()
    } else {
        decode_token_table(&tokens)?
    };
    let mut out = Vec::with_capacity(tags.len());
    for i in 0..tags.len() {
        let l = longs.get(i);
        out.push(match tags.get(i) {
            0 => Ok(RValue::Null),
            1 => Ok(RValue::Bool(l != 0)),
            2 => Ok(RValue::Byte(l as i8)),
            3 => Ok(RValue::Short(l as i16)),
            4 => Ok(RValue::Char(l as u16)),
            5 => Ok(RValue::Int(l as i32)),
            6 => Ok(RValue::Long(l)),
            7 => Ok(RValue::Float(f32::from_bits(l as u32))),
            8 => Ok(RValue::Double(f64::from_bits(l as u64))),
            9 => Ok(RValue::Str(strs.jstr(i).unwrap_or_default())),
            10 => Ok(RValue::Obj {
                handle: Handle(l as i32),
                class: classes.jstr(i).unwrap_or_default(),
            }),
            98 => Ok(RValue::NotRun),
            99 => {
                let r = token_row.get(i) as usize;
                let row = rows
                    .get(r)
                    .cloned()
                    .ok_or_else(|| Thrown::bug(format!("no token row {r}")))?;
                Err(Thrown::Java(Box::new(row)))
            }
            t => return Err(Thrown::bug(format!("invoke result tag {t}"))),
        });
    }
    Ok(out)
}

impl RuntimeService for Session {
    fn hello(&mut self) -> JResult<Hello> {
        let msg = self.call_unflushed(0, op::HELLO, 0, |w| w.i32s(&[PROTOCOL]))?;
        let protocol = msg.tag as i32;
        let argv = msg
            .strs(0)?
            .to_vec()
            .into_iter()
            .map(Option::unwrap_or_default)
            .collect();
        let families = msg.i32s(1)?.to_vec();
        if protocol != PROTOCOL {
            return Err(Thrown::bug(format!(
                "the boot jar speaks boundary protocol {protocol}, the native core {PROTOCOL}"
            )));
        }
        Ok(Hello {
            protocol,
            argv,
            families,
        })
    }

    fn query(&mut self, items: &[Query]) -> JResult<Vec<JResult<QValue>>> {
        let kinds: Vec<i32> = items.iter().map(|q| q.kind).collect();
        let mut a1 = StrColumn::new();
        let mut a2 = StrColumn::new();
        for q in items {
            a1.push_opt(q.arg1.as_ref());
            a2.push_opt(q.arg2.as_ref());
        }
        let msg = self.call(0, op::QUERY, 0, |w| {
            w.i32s(&kinds);
            w.strs(&a1);
            w.strs(&a2);
        })?;
        decode_query(&msg)
    }

    fn invoke(&mut self, calls: &[Invocation]) -> JResult<Vec<JResult<RValue>>> {
        let log = single_effect(effect::INVOKE, |w| write_invocations(w, calls));
        let msg = self.call(0, op::INVOKE, 0, |w| log.encode(w))?;
        decode_invoke(&msg)
    }

    fn invoke_last(&mut self, calls: &[Invocation]) -> JResult<RValue> {
        let results = self.invoke(calls)?;
        let mut release = Vec::new();
        let mut last = Ok(RValue::Null);
        let n = results.len();
        for (i, r) in results.into_iter().enumerate() {
            match r {
                Ok(RValue::Obj { handle, .. }) if i + 1 < n => release.push(handle),
                Ok(RValue::NotRun) => {}
                Ok(v) if i + 1 == n => last = Ok(v),
                Ok(_) => {}
                Err(e) => {
                    last = Err(e);
                    break;
                }
            }
        }
        self.release(&release)?;
        last
    }

    fn invoke_effect(&mut self, calls: &[Invocation]) -> JResult<()> {
        self.emit(effect::INVOKE, |w| write_invocations(w, calls))
    }

    fn print(&mut self, stream: Stream, text: impl Into<Text>) -> JResult<()> {
        let text = text.into();
        self.emit(effect::PRINT, |w| {
            w.int(stream.id()).text(&text);
        })
    }

    fn println(&mut self, stream: Stream, text: impl Into<Text>) -> JResult<()> {
        let text = text.into();
        self.emit(effect::PRINTLN, |w| {
            w.int(stream.id()).text(&text);
        })
    }

    fn newline(&mut self, stream: Stream) -> JResult<()> {
        self.emit(effect::NEWLINE, |w| {
            w.int(stream.id());
        })
    }

    fn write_bytes(&mut self, stream: Stream, bytes: &[u8]) -> JResult<()> {
        self.emit(effect::WRITE, |w| {
            w.int(stream.id()).bytes(bytes);
        })
    }

    fn flush_stream(&mut self, stream: Stream) -> JResult<()> {
        self.emit(effect::FLUSH, |w| {
            w.int(stream.id());
        })
    }

    fn log(&mut self, logger: &str, level: Level, text: impl Into<Text>) -> JResult<()> {
        let id = self.logger_id(logger)?;
        let text = text.into();
        self.emit(effect::LOG, |w| {
            w.int(id).int(level as i32).int(0).text(&text);
        })
    }

    fn log_thrown(&mut self, logger: &str, level: Level, text: impl Into<Text>, thrown: &Thrown) -> JResult<()> {
        refuse_rust_frames(thrown)?;
        let id = self.logger_id(logger)?;
        let text = text.into();
        self.emit(effect::LOG, |w| {
            w.int(id).int(level as i32).int(1).text(&text);
            write_chain(w, thrown);
        })
    }

    fn log_object_thrown(&mut self, logger: &str, level: Level, thrown: &Thrown) -> JResult<()> {
        refuse_rust_frames(thrown)?;
        let id = self.logger_id(logger)?;
        self.emit(effect::LOG, |w| {
            w.int(id).int(level as i32).int(2);
            write_chain(w, thrown);
        })
    }

    fn add_suppressed(&mut self, primary: Thrown, suppressed: &Thrown) -> JResult<Thrown> {
        if primary.is_internal() {
            return Ok(primary);
        }
        let p = self.materialize(&primary)?;
        let q = self.materialize(suppressed)?;
        self.invoke_effect(&[Invocation::call_on(
            p,
            "java.lang.Throwable",
            "addSuppressed",
            &["java.lang.Throwable"],
            vec![JValue::Obj(q)],
        )])?;
        Ok(java_backed(&primary, p))
    }

    fn print_stack_trace(&mut self, stream: Stream, thrown: &Thrown) -> JResult<()> {
        refuse_rust_frames(thrown)?;
        self.emit(effect::PRINT_STACK_TRACE, |w| {
            w.int(stream.id());
            write_chain(w, thrown);
        })
    }

    fn materialize(&mut self, thrown: &Thrown) -> JResult<Handle> {
        if let Some(h) = thrown.handle() {
            return Ok(h);
        }
        let log = single_effect(effect::PRINT_STACK_TRACE, |w| {
            w.int(0);
            write_chain(w, thrown);
        });
        let msg = self.call(0, op::MATERIALIZE, 0, |w| log.encode(w))?;
        Ok(msg.handles(0)?.get(0))
    }

    fn set_property(&mut self, key: &str, value: Option<&JStr>) -> JResult<()> {
        self.emit(effect::SET_PROPERTY, |w| {
            w.rust_str(key).str_opt(value);
        })
    }

    fn set_default_locale(&mut self, language: &str, country: &str, variant: &str) -> JResult<()> {
        self.emit(effect::SET_DEFAULT_LOCALE, |w| {
            w.rust_str(language).rust_str(country).rust_str(variant);
        })
    }

    fn init_class(&mut self, class: &str) -> JResult<()> {
        self.emit(effect::INIT_CLASS, |w| {
            w.rust_str(class);
        })
    }

    fn load_main_class(&mut self, class: &str) -> JResult<()> {
        self.emit(effect::LOAD_MAIN_CLASS, |w| {
            w.rust_str(class);
        })
    }

    fn set_log_levels(&mut self, l: &LogLevels) -> JResult<()> {
        self.emit(effect::SET_LOG_LEVELS, |w| {
            w.rust_str(&l.htsjdk)
                .rust_str(&l.log4j)
                .rust_str(&l.jul)
                .rust_str(&l.minlog)
                .rust_str(&l.logger_config);
        })
    }

    fn capture_begin(&mut self) -> JResult<()> {
        self.call(0, op::CAPTURE_BEGIN, 0, |_| {})?;
        Ok(())
    }

    fn capture_end(&mut self) -> JResult<CapturedOutput> {
        let msg = self.call(0, op::CAPTURE_END, 0, |_| {})?;
        Ok(CapturedOutput::decode(&msg, 0)?)
    }
}

/// Writes an empty token table (a valid nested message with no rows).
pub fn empty_token_table(w: &mut MsgWriter<'_>) {
    let mut buf = Vec::new();
    {
        let mut t = MsgWriter::new(&mut buf);
        let empty = StrColumn::new();
        t.strs(&empty);
        t.strs(&empty);
        t.strs(&empty);
        t.i32s(&[]);
        t.handles(&[]);
        t.i32s(&[0]);
        t.strs(&empty);
        t.finish();
    }
    w.msg(&buf);
}
