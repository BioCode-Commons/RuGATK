//! Rust counterpart of org.broadinstitute.hellbender.engine.ProgressMeter.
#![allow(non_snake_case)]

use crate::java_stack_trace::{AtJavaSite, Site};
use crate::logging_utils::{formatJava, getLogger};
pub use crate::reference_types::Failure as ProgressMeterError;
use jni::objects::{GlobalRef, JObject, JString};
use jni::JNIEnv;

pub type MeterResult<T> = Result<T, ProgressMeterError>;
type Clock = Box<dyn FnMut(&mut JNIEnv) -> MeterResult<i64>>;
pub type Locus = Option<(String, i32)>;

const OWNER: &str = "org.broadinstitute.hellbender.engine.ProgressMeter";

enum CurrentLocus {
    // The existing read and variant walkers supply immutable coordinates.
    Coordinates(Locus),
    // A caller-supplied HTSJDK Locatable may change after update returns.
    Locatable(GlobalRef),
}

enum RecordLabel {
    Text(String),
    Java(GlobalRef),
}

impl RecordLabel {
    fn local<'j>(&self, env: &mut JNIEnv<'j>) -> MeterResult<JString<'j>> {
        Ok(match self {
            Self::Text(s) => env.new_string(s)?,
            Self::Java(s) => env.new_local_ref(s.as_obj())?.into(),
        })
    }
}

pub struct ProgressMeter {
    secondsBetweenUpdates: f64,
    recordsBetweenTimeChecks: i64,
    numRecordsProcessed: i64,
    startTimeMs: i64,
    currentTimeMs: i64,
    lastPrintTimeMs: i64,
    currentLocus: CurrentLocus,
    numLoggerUpdates: i64,
    timeFunction: Clock,
    started: bool,
    stopped: bool,
    disabled: bool,
    recordLabel: RecordLabel,
}

fn currentTimeMillis(env: &mut JNIEnv) -> MeterResult<i64> {
    Ok(env
        .call_static_method("java/lang/System", "currentTimeMillis", "()J", &[])?
        .j()?)
}

fn site(method: &'static str, line: i32) -> Site {
    Site::new(OWNER, method, "ProgressMeter.java", line)
}
fn utility(method: &'static str, line: i32) -> Site {
    Site::new(
        "org.broadinstitute.hellbender.utils.Utils",
        method,
        "Utils.java",
        line,
    )
}

/// Render the real pending JDK/HTSJDK throwable after a foreign callback fails.
pub fn diagnostic(env: &mut JNIEnv, error: ProgressMeterError) -> ProgressMeterError {
    crate::java_stack_trace::diagnostic(env, error, &[])
}

fn nullArgument(method: &'static str, line: i32) -> ProgressMeterError {
    site(method, line).native(
        utility("nonNull", 631).native(utility("nonNull", 643).native(ProgressMeterError(
            3,
            "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
        ))),
    )
}

fn validate(condition: bool, message: &str, method: &'static str, line: i32) -> MeterResult<()> {
    if condition {
        Ok(())
    } else {
        Err(
            site(method, line).native(utility("validate", 814).native(ProgressMeterError(
                3,
                format!("java.lang.IllegalStateException: {message}"),
            ))),
        )
    }
}

fn validateInterval(seconds: f64) -> MeterResult<()> {
    if seconds > 0.0 {
        Ok(())
    } else {
        Err(
            site("<init>", 191).native(utility("validateArg", 798).native(ProgressMeterError(
                3,
                "java.lang.IllegalArgumentException: secondsBetweenUpdates must be > 0.0".into(),
            ))),
        )
    }
}

fn info(env: &mut JNIEnv, message: &JString) -> MeterResult<()> {
    let logger = getLogger(env, OWNER)?;
    env.call_method(logger, "info", "(Ljava/lang/String;)V", &[message.into()])?;
    Ok(())
}

impl Default for ProgressMeter {
    fn default() -> Self {
        Self::initialized(
            Self::DEFAULT_SECONDS_BETWEEN_UPDATES,
            Box::new(Self::DEFAULT_TIME_FUNCTION),
            false,
        )
    }
}

impl ProgressMeter {
    pub const DEFAULT_SECONDS_BETWEEN_UPDATES: f64 = 10.0;
    pub const DEFAULT_RECORDS_BETWEEN_TIME_CHECKS: i64 = 1000;
    pub const DEFAULT_TIME_FUNCTION: fn(&mut JNIEnv) -> MeterResult<i64> = currentTimeMillis;
    pub const MILLISECONDS_PER_SECOND: i64 = 1000;
    pub const MILLISECONDS_PER_MINUTE: i64 = Self::MILLISECONDS_PER_SECOND * 60;
    pub const DEFAULT_RECORD_LABEL: &'static str = "records";

    /// Java ProgressMeter(double).
    pub fn new(secondsBetweenUpdates: f64) -> MeterResult<Self> {
        Self::with_time_function(secondsBetweenUpdates, Self::DEFAULT_TIME_FUNCTION, false)
            .map_err(|e| site("<init>", 148).native(e))
    }
    /// Java ProgressMeter(double, boolean).
    pub fn with_disabled(secondsBetweenUpdates: f64, disabled: bool) -> MeterResult<Self> {
        Self::with_time_function(secondsBetweenUpdates, Self::DEFAULT_TIME_FUNCTION, disabled)
            .map_err(|e| site("<init>", 159).native(e))
    }
    /// Clock supplied by a Rust caller. The default clock invokes System.currentTimeMillis.
    pub fn with_time_function(
        seconds: f64,
        clock: impl FnMut(&mut JNIEnv) -> MeterResult<i64> + 'static,
        disabled: bool,
    ) -> MeterResult<Self> {
        validateInterval(seconds)?;
        Ok(Self::initialized(seconds, Box::new(clock), disabled))
    }
    /// Java package constructor ProgressMeter(double, LongSupplier).
    pub fn with_java_time_function(
        env: &mut JNIEnv,
        seconds: f64,
        supplier: &JObject,
    ) -> MeterResult<Self> {
        Self::with_java_time_function_and_disabled(env, seconds, supplier, false)
            .map_err(|e| site("<init>", 174).propagates(env, e))
    }
    /// Java package constructor ProgressMeter(double, LongSupplier, boolean).
    pub fn with_java_time_function_and_disabled(
        env: &mut JNIEnv,
        seconds: f64,
        supplier: &JObject,
        disabled: bool,
    ) -> MeterResult<Self> {
        if supplier.is_null() {
            return Err(nullArgument("<init>", 190));
        }
        validateInterval(seconds)?;
        let supplier = env.new_global_ref(supplier)?;
        Ok(Self::initialized(
            seconds,
            Box::new(move |env| Ok(env.call_method(&supplier, "getAsLong", "()J", &[])?.j()?)),
            disabled,
        ))
    }

    fn initialized(seconds: f64, clock: Clock, disabled: bool) -> Self {
        Self {
            secondsBetweenUpdates: seconds,
            recordsBetweenTimeChecks: Self::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS,
            numRecordsProcessed: 0,
            startTimeMs: 0,
            currentTimeMs: 0,
            lastPrintTimeMs: 0,
            currentLocus: CurrentLocus::Coordinates(None),
            numLoggerUpdates: 0,
            timeFunction: clock,
            started: false,
            stopped: false,
            disabled,
            recordLabel: RecordLabel::Text(Self::DEFAULT_RECORD_LABEL.into()),
        }
    }
    pub fn setRecordLabel<'a>(&mut self, label: impl Into<Option<&'a str>>) -> MeterResult<()> {
        self.recordLabel = RecordLabel::Text(
            label
                .into()
                .ok_or_else(|| nullArgument("setRecordLabel", 214))?
                .to_owned(),
        );
        Ok(())
    }
    /// Retain a Java String without converting its UTF-16 code units to Rust text.
    pub fn setRecordLabelJava(&mut self, env: &mut JNIEnv, label: &JString) -> MeterResult<()> {
        if label.is_null() {
            return Err(nullArgument("setRecordLabel", 214));
        }
        self.recordLabel = RecordLabel::Java(env.new_global_ref(label)?);
        Ok(())
    }
    pub fn setRecordsBetweenTimeChecks(&mut self, n: i64) {
        self.recordsBetweenTimeChecks = n
    }
    pub fn start(&mut self, env: &mut JNIEnv) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        validate(
            !self.started,
            "the progress meter has been started already",
            "start",
            227,
        )?;
        validate(
            !self.stopped,
            "the progress meter has been stopped already",
            "start",
            228,
        )?;
        self.started = true;
        env.with_local_frame(32, |env| {
            let msg = env.new_string("Starting traversal")?;
            info(env, &msg)?;
            self.printHeader(env)
        })?;
        self.startTimeMs = (self.timeFunction)(env).at(env, site("start", 233))?;
        self.currentTimeMs = self.startTimeMs;
        self.lastPrintTimeMs = self.startTimeMs;
        self.numRecordsProcessed = 0;
        self.numLoggerUpdates = 0;
        self.currentLocus = CurrentLocus::Coordinates(None);
        Ok(())
    }

    /// Lazy conversion for walkers that already hold an immutable GATK SimpleInterval.
    pub fn update<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        locus: impl FnOnce(&mut JNIEnv<'j>) -> MeterResult<Locus>,
    ) -> MeterResult<()> {
        self.advance(env, |e| locus(e).map(CurrentLocus::Coordinates), None)
    }
    pub fn update_by<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        locus: impl FnOnce(&mut JNIEnv<'j>) -> MeterResult<Locus>,
        increase: i64,
    ) -> MeterResult<()> {
        self.advance(
            env,
            |e| locus(e).map(CurrentLocus::Coordinates),
            Some(increase),
        )
    }
    /// Java update(Locatable). Only the object reference is retained on a polling boundary.
    pub fn update_locatable(&mut self, env: &mut JNIEnv, locus: &JObject) -> MeterResult<()> {
        self.advance(env, |e| Self::retainLocus(e, locus), None)
    }
    /// Java update(Locatable, long).
    pub fn update_locatable_by(
        &mut self,
        env: &mut JNIEnv,
        locus: &JObject,
        increase: i64,
    ) -> MeterResult<()> {
        self.advance(env, |e| Self::retainLocus(e, locus), Some(increase))
    }
    fn retainLocus(env: &mut JNIEnv, locus: &JObject) -> MeterResult<CurrentLocus> {
        if locus.is_null() {
            Ok(CurrentLocus::Coordinates(None))
        } else {
            Ok(CurrentLocus::Locatable(env.new_global_ref(locus)?))
        }
    }
    fn advance<'j>(
        &mut self,
        env: &mut JNIEnv<'j>,
        locus: impl FnOnce(&mut JNIEnv<'j>) -> MeterResult<CurrentLocus>,
        increase: Option<i64>,
    ) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        self.requireActive("update", if increase.is_some() { 280 } else { 253 })?;
        let old = self.numRecordsProcessed;
        self.numRecordsProcessed = old.wrapping_add(increase.unwrap_or(1));
        let interval = self.recordsBetweenTimeChecks;
        if interval == 0 {
            return Err(
                site("update", if increase.is_some() { 284 } else { 256 }).native(
                    ProgressMeterError(3, "java.lang.ArithmeticException: / by zero".into()),
                ),
            );
        }
        let poll = if increase.is_some() {
            old.wrapping_div(interval) != self.numRecordsProcessed.wrapping_div(interval)
        } else {
            self.numRecordsProcessed.wrapping_rem(interval) == 0
        };
        if poll {
            self.currentTimeMs = (self.timeFunction)(env).at(
                env,
                site("update", if increase.is_some() { 285 } else { 257 }),
            )?;
            self.currentLocus = locus(env)?;
            if self.secondsSinceLastPrint() >= self.secondsBetweenUpdates {
                env.with_local_frame(32, |env| self.printProgress(env)).at(
                    env,
                    site("update", if increase.is_some() { 288 } else { 261 }),
                )?;
                self.lastPrintTimeMs = self.currentTimeMs;
            }
        }
        Ok(())
    }
    fn requireActive(&self, method: &'static str, startLine: i32) -> MeterResult<()> {
        validate(
            self.started,
            "the progress meter has not been started yet",
            method,
            startLine,
        )?;
        validate(
            !self.stopped,
            "the progress meter has been stopped already",
            method,
            startLine + 1,
        )
    }
    pub fn stop(&mut self, env: &mut JNIEnv) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        self.requireActive("stop", 303)?;
        self.stopped = true;
        self.currentTimeMs = (self.timeFunction)(env).at(env, site("stop", 306))?;
        env.with_local_frame(64, |env| {
            self.printProgress(env).at(env, site("stop", 308))?;
            let count =
                env.new_object("java/lang/Long", "(J)V", &[self.numRecordsProcessed.into()])?;
            let label = self.recordLabel.local(env)?;
            let minutes = env.new_object(
                "java/lang/Double",
                "(D)V",
                &[self.elapsedTimeInMinutes().into()],
            )?;
            let msg = formatJava(
                env,
                "Traversal complete. Processed %d total %s in %.1f minutes.",
                &[&count, &label, &minutes],
            )?;
            info(env, &msg)
        })
    }
    fn printHeader(&self, env: &mut JNIEnv) -> MeterResult<()> {
        let label = self.recordLabel.local(env)?;
        let locus = env.new_string("Current Locus")?;
        let elapsed = env.new_string("Elapsed Minutes")?;
        let count = Self::columnLabel(env, &label, " Processed")?;
        let rate = Self::columnLabel(env, &label, "/Minute")?;
        let msg = formatJava(
            env,
            "%20s  %15s  %20s  %15s",
            &[&locus, &elapsed, &count, &rate],
        )?;
        info(env, &msg)
    }
    fn columnLabel<'j>(
        env: &mut JNIEnv<'j>,
        label: &JString,
        suffix: &str,
    ) -> MeterResult<JString<'j>> {
        let capitalized = env
            .call_static_method(
                "org/apache/commons/lang3/StringUtils",
                "capitalize",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[label.into()],
            )?
            .l()?;
        let suffix = env.new_string(suffix)?;
        Ok(env
            .call_method(
                capitalized,
                "concat",
                "(Ljava/lang/String;)Ljava/lang/String;",
                &[(&suffix).into()],
            )?
            .l()?
            .into())
    }
    fn printProgress(&mut self, env: &mut JNIEnv) -> MeterResult<()> {
        self.numLoggerUpdates = self.numLoggerUpdates.wrapping_add(1);
        let locus = self
            .currentLocusString(env)
            .at(env, site("printProgress", 328))?;
        let elapsed = env.new_object(
            "java/lang/Double",
            "(D)V",
            &[self.elapsedTimeInMinutes().into()],
        )?;
        let count = env.new_object("java/lang/Long", "(J)V", &[self.numRecordsProcessed.into()])?;
        let rate = env.new_object("java/lang/Double", "(D)V", &[self.processingRate().into()])?;
        let msg = formatJava(
            env,
            "%20s  %15.1f  %20d  %15.1f",
            &[&locus, &elapsed, &count, &rate],
        )?;
        info(env, &msg)
    }
    fn currentLocusString<'j>(&self, env: &mut JNIEnv<'j>) -> MeterResult<JString<'j>> {
        match &self.currentLocus {
            CurrentLocus::Coordinates(None) => Ok(env.new_string("unmapped")?),
            CurrentLocus::Coordinates(Some((contig, start))) => {
                Ok(env.new_string(format!("{contig}:{start}"))?)
            }
            CurrentLocus::Locatable(locus) => {
                let contig = env
                    .call_method(locus, "getContig", "()Ljava/lang/String;", &[])
                    .at(env, site("currentLocusString", 384))?
                    .l()?;
                let start = env
                    .call_method(locus, "getStart", "()I", &[])
                    .at(env, site("currentLocusString", 384))?
                    .i()?;
                let b = env.new_object("java/lang/StringBuilder", "()V", &[])?;
                env.call_method(
                    &b,
                    "append",
                    "(Ljava/lang/String;)Ljava/lang/StringBuilder;",
                    &[(&contig).into()],
                )?;
                env.call_method(
                    &b,
                    "append",
                    "(C)Ljava/lang/StringBuilder;",
                    &[u16::from(b':').into()],
                )?;
                env.call_method(
                    &b,
                    "append",
                    "(I)Ljava/lang/StringBuilder;",
                    &[start.into()],
                )?;
                Ok(JString::from(
                    env.call_method(&b, "toString", "()Ljava/lang/String;", &[])?
                        .l()?,
                ))
            }
        }
    }
    pub fn elapsedTimeInMinutes(&self) -> f64 {
        self.currentTimeMs.wrapping_sub(self.startTimeMs) as f64
            / Self::MILLISECONDS_PER_MINUTE as f64
    }
    pub fn secondsSinceLastPrint(&self) -> f64 {
        self.currentTimeMs.wrapping_sub(self.lastPrintTimeMs) as f64
            / Self::MILLISECONDS_PER_SECOND as f64
    }
    pub fn processingRate(&self) -> f64 {
        self.numRecordsProcessed as f64 / self.elapsedTimeInMinutes()
    }
    pub fn numLoggerUpdates(&self) -> i64 {
        self.numLoggerUpdates
    }
    pub fn numRecordsProcessed(&self) -> i64 {
        self.numRecordsProcessed
    }
    pub fn started(&self) -> bool {
        self.started
    }
    pub fn stopped(&self) -> bool {
        self.stopped
    }
}
