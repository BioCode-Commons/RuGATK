//! The session: one run's connection to the JVM.
//!
//! A [`Session`] owns the channel, the pending effect log, the interned logger ids, the
//! per-run "static fields" of ported classes and the counters for the provenance record.
//! Every service family is a trait implemented for `Session` (see `rugatk/spi`).
//!
//! Flush rules (docs/BOUNDARY.md):
//! - [`Session::call`] flushes the effect log before every call, so Java-side work and
//!   output stay in program order. Only [`Session::call_unflushed`] skips it, for calls that
//!   neither write output nor change JVM state.
//! - Ported code raises an exception it composes in Rust through [`Session::raise`], which
//!   flushes first: if a pending effect fails, that earlier exception is the one raised.
//! - The launcher flushes at exit.
//! - With `RUGATK_BATCH_SIZE=N` the log is also flushed every N effects. The default flushes
//!   only for the rules above or when the operands reach [`FLUSH_BYTES`]. Output must be
//!   identical for every batch size; the harness checks 1, 7, 4096 and the default.
//!
//! Code that catches an exception from an effect in upstream Java (`try { writer.add(x) }
//! catch ...`) must call [`Session::flush`] right after the effect, so the exception
//! surfaces at the same point.

use super::channel::{Channel, ChannelError, Status, TransportStats};
use super::effects::{EffectKind, EffectLog, EffectWriter};
use super::throwable::{JResult, Thrown, decode_token};
use super::wire::{Handle, Msg, MsgWriter};
use crate::java::lang::JStr::JStr;
use crate::rugatk::spi::runtime::{effect, op};
use std::any::{Any, TypeId};
use std::time::Instant;

/// Size of pending operands at which the log is flushed regardless of the batch size.
pub const FLUSH_BYTES: usize = 8 << 20;
/// Number of service families with their own counters (0..15).
pub const FAMILIES: usize = 16;

/// Counters reported in the provenance record.
#[derive(Clone, Debug, Default)]
pub struct SessionStats {
    /// Calls by service family, effect flushes included (family 0).
    pub calls_by_family: [u64; FAMILIES],
    pub flushes: u64,
    pub effects: u64,
    /// Calls the launcher made only to write the provenance record.
    pub provenance_calls: u64,
    /// Record columns read through the slow single-slot call, by (service family, column):
    /// the provenance field `undeclared_accesses`. B2/B3 count them with
    /// [`Session::note_undeclared_access`].
    pub undeclared: std::collections::BTreeMap<(u16, String), u64>,
}

/// The index of the failing effect of the last failed flush.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FailedEffect {
    /// Index within the flushed batch.
    pub index: usize,
    /// Number of effects in the batch.
    pub batch: usize,
}

pub struct Session {
    chan: Box<dyn Channel>,
    effects: EffectLog,
    batch_size: Option<usize>,
    flush_every: usize,
    stats: SessionStats,
    loggers: Vec<JStr>,
    statics: Vec<(TypeId, Box<dyn Any>)>,
    last_failed_effect: Option<FailedEffect>,
    started: Instant,
}

/// Reads `RUGATK_BATCH_SIZE` (see [`parse_batch_size`]); unset means the default.
pub fn batch_size_from_env() -> Result<Option<usize>, String> {
    match std::env::var("RUGATK_BATCH_SIZE") {
        Err(std::env::VarError::NotPresent) => Ok(None),
        Err(e) => Err(format!("RUGATK_BATCH_SIZE: {e}")),
        Ok(v) => parse_batch_size(&v),
    }
}

/// A value of `RUGATK_BATCH_SIZE`: a positive integer, or empty or `default` for the default.
pub fn parse_batch_size(v: &str) -> Result<Option<usize>, String> {
    if v.is_empty() || v == "default" {
        return Ok(None);
    }
    match v.parse::<usize>() {
        Ok(n) if n > 0 => Ok(Some(n)),
        _ => Err(format!(
            "RUGATK_BATCH_SIZE must be a positive integer, not {v:?}"
        )),
    }
}

impl Session {
    /// A session over `chan` with the given batch size (`None`: the default).
    pub fn new(chan: Box<dyn Channel>, batch_size: Option<usize>) -> Session {
        Session {
            chan,
            effects: EffectLog::new(),
            batch_size,
            flush_every: batch_size.unwrap_or(usize::MAX),
            stats: SessionStats::default(),
            loggers: Vec::new(),
            statics: Vec::new(),
            last_failed_effect: None,
            started: Instant::now(),
        }
    }

    /// The batch size requested by `RUGATK_BATCH_SIZE`, if any.
    pub fn batch_size(&self) -> Option<usize> {
        self.batch_size
    }

    /// The batch size a source or sink should use: the requested one, else `default`.
    pub fn batch_size_or(&self, default: usize) -> usize {
        self.batch_size.unwrap_or(default)
    }

    pub fn stats(&self) -> &SessionStats {
        &self.stats
    }

    pub fn stats_mut(&mut self) -> &mut SessionStats {
        &mut self.stats
    }

    pub fn transport_stats(&self) -> TransportStats {
        self.chan.stats()
    }

    pub fn channel_description(&self) -> String {
        self.chan.describe()
    }

    pub fn started(&self) -> Instant {
        self.started
    }

    /// The failing effect of the last flush that failed.
    pub fn last_failed_effect(&self) -> Option<FailedEffect> {
        self.last_failed_effect
    }

    /// Number of pending effects.
    pub fn pending_effects(&self) -> usize {
        self.effects.len()
    }

    /// Discards pending effects (only after an internal error).
    pub fn discard_effects(&mut self) {
        self.effects.clear();
    }

    /// Calls `op` of `service` after flushing the effect log.
    pub fn call(
        &mut self,
        service: u32,
        op: u32,
        handle: i64,
        build: impl FnOnce(&mut MsgWriter<'_>),
    ) -> JResult<Msg<'_>> {
        self.flush()?;
        self.call_unflushed(service, op, handle, build)
    }

    /// Calls without flushing: only for calls with no output and no JVM-state change.
    pub fn call_unflushed(
        &mut self,
        service: u32,
        op: u32,
        handle: i64,
        build: impl FnOnce(&mut MsgWriter<'_>),
    ) -> JResult<Msg<'_>> {
        let buf = self.chan.request();
        buf.clear();
        let mut w = MsgWriter::new(buf);
        build(&mut w);
        w.finish();
        self.stats.calls_by_family[service as usize % FAMILIES] += 1;
        let (status, bytes) = self.chan.send(service, op, handle).map_err(bug)?;
        let msg = Msg::parse(bytes)?;
        match status {
            Status::Ok => Ok(msg),
            Status::Exception => Err(decode_token(&msg, 0)?),
            Status::Protocol => Err(Thrown::bug(format!(
                "Java rejected service {service} op {op}: {}",
                decode_token(&msg, 0)?
            ))),
            Status::TooSmall => Err(Thrown::bug("channel returned TooSmall")),
        }
    }

    /// Appends an effect; flushes when the batch size or [`FLUSH_BYTES`] is reached.
    pub fn emit(
        &mut self,
        kind: EffectKind,
        operands: impl FnOnce(&mut EffectWriter<'_>),
    ) -> JResult<()> {
        {
            let mut w = self.effects.push(kind);
            operands(&mut w);
        }
        if self.effects.len() >= self.flush_every || self.effects.bytes() >= FLUSH_BYTES {
            self.flush()?;
        }
        Ok(())
    }

    /// Replays the pending effects in Java. On failure the effects after the failing one
    /// are dropped, [`Session::last_failed_effect`] names it, and its exception is returned.
    pub fn flush(&mut self) -> JResult<()> {
        if self.effects.is_empty() {
            return Ok(());
        }
        let n = self.effects.len();
        let buf = self.chan.request();
        buf.clear();
        let mut w = MsgWriter::new(buf);
        self.effects.encode(&mut w);
        w.finish();
        self.effects.clear();
        self.stats.calls_by_family[0] += 1;
        self.stats.flushes += 1;
        self.stats.effects += n as u64;
        let (status, bytes) = self.chan.send(0, op::REPLAY, 0).map_err(bug)?;
        let msg = Msg::parse(bytes)?;
        match status {
            Status::Ok => Ok(()),
            Status::Exception => {
                // Effects after the failing one were dropped, logger definitions included.
                self.loggers.clear();
                self.last_failed_effect = Some(FailedEffect {
                    index: msg.tag as usize,
                    batch: n,
                });
                Err(decode_token(&msg, 0)?)
            }
            Status::Protocol => Err(Thrown::bug(format!(
                "Java rejected an effect log: {}",
                decode_token(&msg, 0)?
            ))),
            Status::TooSmall => Err(Thrown::bug("channel returned TooSmall")),
        }
    }

    /// Prepares an exception composed in Rust for raising: flushes first, and if a pending
    /// effect fails, returns that earlier exception instead.
    pub fn raise(&mut self, thrown: Thrown) -> Thrown {
        match self.flush() {
            Ok(()) => thrown,
            Err(earlier) => earlier,
        }
    }

    /// Releases a retained Java object (an effect, applied at the next flush).
    pub fn release(&mut self, handles: &[Handle]) -> JResult<()> {
        let handles: Vec<Handle> = handles.iter().copied().filter(|h| !h.is_null()).collect();
        if handles.is_empty() {
            return Ok(());
        }
        self.emit(effect::RELEASE, |w| {
            w.int(handles.len() as i32);
            for h in &handles {
                w.handle(*h);
            }
        })
    }

    /// Counts a record column read through the slow single-slot call (see the provenance
    /// field `undeclared_accesses`).
    pub fn note_undeclared_access(&mut self, family: u16, column: &str) {
        *self
            .stats
            .undeclared
            .entry((family, column.to_owned()))
            .or_insert(0) += 1;
    }

    /// The id of a log4j logger, defining it in Java on first use.
    pub fn logger_id(&mut self, name: &str) -> JResult<i32> {
        if let Some(i) = self.loggers.iter().position(|n| *n == name) {
            return Ok(i as i32 + 1);
        }
        self.loggers.push(JStr::from(name));
        let id = self.loggers.len() as i32;
        self.emit(effect::DEFINE_LOGGER, |w| {
            w.int(id).rust_str(name);
        })?;
        Ok(id)
    }

    /// Per-run state of a ported class (its Java static fields), created on first use.
    pub fn statics<T: Any + Default>(&mut self) -> &mut T {
        let id = TypeId::of::<T>();
        let i = match self.statics.iter().position(|(t, _)| *t == id) {
            Some(i) => i,
            None => {
                self.statics.push((id, Box::new(T::default())));
                self.statics.len() - 1
            }
        };
        self.statics[i]
            .1
            .downcast_mut::<T>()
            .expect("statics entry has its TypeId's type")
    }
}

fn bug(e: ChannelError) -> Thrown {
    Thrown::bug(e.to_string())
}
