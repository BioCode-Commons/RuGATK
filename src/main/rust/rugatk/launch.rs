//! The native route (S0a): what `Boundary.run()` does after Boot has loaded the library.
//!
//! 1. Handshake (`HELLO`): protocol version and the command line.
//! 2. Strict mode: a command that is not registered fails with [`UNSUPPORTED`] before any
//!    JVM-global state changes; nothing falls back to stock.
//! 3. The ported `Main`: its static initialiser, then `mainEntry`, which maps exceptions to
//!    exit statuses exactly as stock does.
//! 4. Exit: the pending effects are flushed, the provenance record is written when
//!    `RUGATK_PROVENANCE_OUT` is set (also when the command fails), and Boot is told to
//!    return, call `System.exit`, or rethrow.
//!
//! A Rust panic is caught here and becomes [`INTERNAL_ERROR`]; RuGATK's own failures print
//! one line on standard error that starts with `RuGATK`.
//!
//! Environment: `RUGATK_BATCH_SIZE` (flush every N effects; see `boundary::session`),
//! `RUGATK_RECORD=<file>` (record the traffic for replay tests), `RUGATK_PROVENANCE_OUT`,
//! `RUGATK_PROVENANCE_SHA256` (digests the launcher computed, as `sha256sum` lines).

use crate::java::lang::JStr::JStr;
use crate::org::broadinstitute::hellbender::Main::{self, MainExit};
use crate::rugatk::boundary::channel::{Channel, TransportStats};
use crate::rugatk::boundary::replay::RecordingChannel;
use crate::rugatk::boundary::session::{Session, SessionStats, batch_size_from_env};
use crate::rugatk::boundary::throwable::{InternalKind, Thrown};
use crate::rugatk::registry;
use crate::rugatk::spi::runtime::{Query, RuntimeService, Stream, query};
use std::fmt::Write as _;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::Path;
use std::sync::Mutex;
use std::time::Instant;

/// Exit status of a RuGATK internal error: a boundary bug or a Rust panic.
pub const INTERNAL_ERROR: i32 = 70;
/// Exit status when strict mode meets something the native code does not support.
pub const UNSUPPORTED: i32 = 69;
/// Boot rethrows the throwable whose handle is in the low 32 bits.
pub const RETHROW: i64 = 1 << 32;

/// What the run did, for the provenance record.
#[derive(Clone, Debug, Default)]
pub struct Outcome {
    pub tool: Option<String>,
    pub tool_class: Option<&'static str>,
    pub registered: bool,
    pub verified: bool,
    /// `return`, `exit`, `escape`, `unsupported` or `internal-error`.
    pub exit_kind: &'static str,
    pub exit_status: i32,
    pub message: Option<String>,
    pub batch_size: Option<usize>,
}

static PANIC: Mutex<Option<String>> = Mutex::new(None);

fn install_panic_hook() {
    std::panic::set_hook(Box::new(|info| {
        let message = if let Some(s) = info.payload().downcast_ref::<&str>() {
            (*s).to_owned()
        } else if let Some(s) = info.payload().downcast_ref::<String>() {
            s.clone()
        } else {
            "a panic without a message".to_owned()
        };
        let at = info
            .location()
            .map(|l| format!(" at {}:{}", l.file(), l.line()))
            .unwrap_or_default();
        if let Ok(mut p) = PANIC.lock() {
            *p = Some(format!("{message}{at}"));
        }
    }));
}

/// Runs the command over `chan`; returns Boot's next step: 0 return, 1..=255 exit status,
/// or [`RETHROW`] | handle.
pub fn run(chan: Box<dyn Channel>) -> i64 {
    install_panic_hook();
    let started = Instant::now();
    let batch = batch_size_from_env();
    let chan: Box<dyn Channel> = match std::env::var_os("RUGATK_RECORD") {
        Some(path) if !path.is_empty() => match RecordingChannel::create(chan, Path::new(&path)) {
            Ok(r) => Box::new(r),
            Err(e) => {
                eprintln!("RuGATK internal error: RUGATK_RECORD: {e}");
                return i64::from(INTERNAL_ERROR);
            }
        },
        _ => chan,
    };
    let mut s = Session::new(chan, batch.clone().ok().flatten());
    let mut outcome = Outcome {
        batch_size: batch.clone().ok().flatten(),
        ..Outcome::default()
    };
    let result = catch_unwind(AssertUnwindSafe(|| {
        run_command(&mut s, &mut outcome, batch.err())
    }));
    let next = match result {
        Ok(Ok(MainExit::Return)) => {
            outcome.exit_kind = "return";
            0
        }
        Ok(Ok(MainExit::Exit(status))) => {
            outcome.exit_kind = "exit";
            outcome.exit_status = status;
            i64::from(status)
        }
        Ok(Ok(MainExit::Escape(t))) => {
            outcome.exit_kind = "escape";
            outcome.exit_status = 1;
            match s.materialize(&t) {
                Ok(h) => RETHROW | i64::from(h.0 as u32),
                Err(e) => internal(&mut s, &mut outcome, &e),
            }
        }
        Ok(Err(e)) => internal(&mut s, &mut outcome, &e),
        Err(_) => {
            s.discard_effects();
            let message = PANIC
                .lock()
                .ok()
                .and_then(|mut p| p.take())
                .unwrap_or_else(|| "a panic".to_owned());
            internal(&mut s, &mut outcome, &Thrown::bug(format!("panic: {message}")))
        }
    };
    let command_stats = s.transport_stats();
    let session_stats = s.stats().clone();
    if let Some(out) = std::env::var_os("RUGATK_PROVENANCE_OUT").filter(|p| !p.is_empty()) {
        let json = provenance(&mut s, &outcome, command_stats, &session_stats, started);
        if let Err(e) = std::fs::write(Path::new(&out), json) {
            eprintln!("RuGATK internal error: cannot write the provenance record: {e}");
            if next == 0 {
                return i64::from(INTERNAL_ERROR);
            }
        }
    }
    next
}

fn run_command(
    s: &mut Session,
    outcome: &mut Outcome,
    batch_error: Option<String>,
) -> Result<MainExit, Thrown> {
    let hello = s.hello()?;
    let name = hello
        .argv
        .first()
        .map(JStr::to_string_lossy)
        .unwrap_or_default();
    outcome.tool = Some(name.clone());
    if let Some(e) = batch_error {
        return Err(Thrown::unsupported(e));
    }
    let Some(tool) = registry::find(&name) else {
        return Err(Thrown::unsupported(format!(
            "{name} has no native implementation (RUGATK_BACKEND=rust never falls back to stock)"
        )));
    };
    outcome.registered = true;
    outcome.verified = tool.verified;
    outcome.tool_class = Some(tool.class);
    Main::clinit(s)?;
    let exit = Main::mainEntry(s, &hello.argv)?;
    s.flush()?;
    Ok(exit)
}

/// Prints a RuGATK failure on standard error and returns its exit status.
fn internal(s: &mut Session, outcome: &mut Outcome, e: &Thrown) -> i64 {
    let (status, line) = match e {
        Thrown::Internal(i) if i.kind == InternalKind::Unsupported => (
            UNSUPPORTED,
            format!("RuGATK: not supported natively: {}", i.message),
        ),
        Thrown::Internal(i) => (INTERNAL_ERROR, format!("RuGATK internal error: {}", i.message)),
        other => (
            INTERNAL_ERROR,
            format!("RuGATK internal error: unhandled exception {other}"),
        ),
    };
    outcome.exit_kind = if status == UNSUPPORTED {
        "unsupported"
    } else {
        "internal-error"
    };
    outcome.exit_status = status;
    outcome.message = Some(line.clone());
    let printed = s
        .println(Stream::Err, line.as_str())
        .and_then(|()| s.flush());
    if printed.is_err() {
        eprintln!("{line}");
    }
    i64::from(status)
}

fn json_str(out: &mut String, v: &str) {
    out.push('"');
    for c in v.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

fn json_opt(out: &mut String, v: Option<&str>) {
    match v {
        Some(v) => json_str(out, v),
        None => out.push_str("null"),
    }
}

/// Digests the launcher passed in `RUGATK_PROVENANCE_SHA256` (`<hex>  <path>` lines).
fn launcher_digest(path: &str) -> Option<String> {
    let lines = std::env::var("RUGATK_PROVENANCE_SHA256").ok()?;
    lines.lines().find_map(|l| {
        let (hex, p) = l.split_once(' ')?;
        (p.trim_start_matches([' ', '*']) == path).then(|| hex.to_owned())
    })
}

/// Path and SHA-256 of one artifact; the digest comes from the launcher when it hashed the
/// same path, else from the JVM.
fn artifact(s: &mut Session, path: Option<String>) -> (Option<String>, Option<String>) {
    let Some(path) = path else {
        return (None, None);
    };
    if let Some(d) = launcher_digest(&path) {
        return (Some(path), Some(d));
    }
    let digest = s
        .query(&[Query::with(query::SHA256_FILE, &path)])
        .ok()
        .and_then(|mut v| v.remove(0).ok())
        .and_then(|v| v.into_str().ok().flatten())
        .map(|d| d.to_string_lossy());
    (Some(path), digest)
}

fn provenance(
    s: &mut Session,
    o: &Outcome,
    t: TransportStats,
    st: &SessionStats,
    started: Instant,
) -> String {
    let paths = s
        .query(&[
            Query::with(query::SYSTEM_PROPERTY, "rugatk.core"),
            Query::with(query::CODE_SOURCE, "org.biocodecommons.rugatk.boot.Boot"),
            Query::with(query::CODE_SOURCE, "org.broadinstitute.hellbender.Main"),
        ])
        .ok()
        .map(|v| {
            v.into_iter()
                .map(|r| {
                    r.ok()
                        .and_then(|q| q.into_str().ok().flatten())
                        .map(|p| p.to_string_lossy())
                })
                .collect::<Vec<_>>()
        })
        .unwrap_or_else(|| vec![None, None, None]);
    let core = artifact(s, paths[0].clone());
    let boot = artifact(s, paths[1].clone());
    let pinned = artifact(s, paths[2].clone());
    let mut j = String::from("{\n");
    j.push_str(
        "  \"schema\": \"rugatk-provenance/1\",\n  \"writer\": \"native\",\n  \"route\": \"native\",\n  \"tool\": ",
    );
    json_opt(&mut j, o.tool.as_deref());
    j.push_str(",\n  \"tool_class\": ");
    json_opt(&mut j, o.tool_class);
    let _ = write!(
        j,
        ",\n  \"registered\": {},\n  \"verified\": {}",
        o.registered, o.verified
    );
    for (key, (path, digest)) in [("core", &core), ("boot_jar", &boot), ("pinned_jar", &pinned)] {
        let _ = write!(j, ",\n  \"{key}_sha256\": ");
        json_opt(&mut j, digest.as_deref());
        let _ = write!(j, ",\n  \"{key}_path\": ");
        json_opt(&mut j, path.as_deref());
    }
    let _ = write!(j, ",\n  \"jni_calls\": {}", t.transport_calls);
    j.push_str(",\n  \"undeclared_accesses\": [");
    for (i, ((family, column), count)) in st.undeclared.iter().enumerate() {
        if i > 0 {
            j.push(',');
        }
        let _ = write!(j, "\n    {{\"service\": {family}, \"column\": ");
        json_str(&mut j, column);
        let _ = write!(j, ", \"count\": {count}}}");
    }
    if !st.undeclared.is_empty() {
        j.push_str("\n  ");
    }
    j.push(']');
    let _ = write!(
        j,
        ",\n  \"exit\": {{\"kind\": \"{}\", \"status\": {}}}",
        if o.exit_kind.is_empty() {
            "internal-error"
        } else {
            o.exit_kind
        },
        o.exit_status
    );
    j.push_str(",\n  \"message\": ");
    json_opt(&mut j, o.message.as_deref());
    j.push_str(",\n  \"calls_by_family\": {");
    let mut first = true;
    for (family, n) in st.calls_by_family.iter().enumerate() {
        if *n > 0 {
            let _ = write!(j, "{}\"{family}\": {n}", if first { "" } else { ", " });
            first = false;
        }
    }
    j.push('}');
    let _ = write!(
        j,
        ",\n  \"effects\": {},\n  \"flushes\": {},\n  \"resumes\": {},\n  \"request_bytes\": {},\n  \"response_bytes\": {},\n  \"boundary_nanos\": {},\n  \"native_nanos\": {}",
        st.effects,
        st.flushes,
        t.resumes,
        t.request_bytes,
        t.response_bytes,
        t.nanos,
        started.elapsed().as_nanos()
    );
    j.push_str(",\n  \"batch_size\": ");
    match o.batch_size {
        Some(n) => {
            let _ = write!(j, "{n}");
        }
        None => j.push_str("null"),
    }
    j.push_str(",\n  \"channel\": ");
    json_str(&mut j, &s.channel_description());
    j.push_str("\n}\n");
    j
}
