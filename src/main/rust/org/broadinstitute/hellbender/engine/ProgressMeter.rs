//! GATK 4.7.0.0 progress messages and time-check boundaries.
#![allow(non_snake_case)]

pub use crate::failure::Failure as ProgressMeterError;
use rupicard_jdk::java::{lang::j_str::JStr, util::formatter::DoubleFormat};
use std::{
    sync::LazyLock,
    time::{SystemTime, UNIX_EPOCH},
};

pub type MeterResult<T> = Result<T, ProgressMeterError>;
pub type Locus = Option<(String, i32)>;
type Clock<'a> = Box<dyn FnMut() -> MeterResult<i64> + 'a>;

enum CurrentLocus<'a> {
    Coordinates(Locus),
    // A mutable locatable is read at print time, even if it was retained
    // during an earlier update that did not print a progress row.
    Locatable(Box<dyn Fn() -> MeterResult<Locus> + 'a>),
}

pub struct ProgressMeter<'a> {
    secondsBetweenUpdates: f64,
    recordsBetweenTimeChecks: i64,
    numRecordsProcessed: i64,
    startTimeMs: i64,
    currentTimeMs: i64,
    lastPrintTimeMs: i64,
    currentLocus: CurrentLocus<'a>,
    numLoggerUpdates: i64,
    timeFunction: Clock<'a>,
    started: bool,
    stopped: bool,
    disabled: bool,
    recordLabel: String,
    logger: Box<dyn FnMut(&str) + 'a>,
}

fn currentTimeMillis() -> MeterResult<i64> {
    Ok(match SystemTime::now().duration_since(UNIX_EPOCH) {
        Ok(time) => time.as_millis() as i64,
        Err(before) => (before.duration().as_nanos().div_ceil(1_000_000) as i64).wrapping_neg(),
    })
}

fn validate(condition: bool, message: &str) -> MeterResult<()> {
    if condition {
        Ok(())
    } else {
        Err(ProgressMeterError(
            3,
            format!("java.lang.IllegalStateException: {message}"),
        ))
    }
}

// StringUtils.capitalize changes only the first code point. Character.toTitleCase
// is a single-code-point operation, so a full uppercase expansion is not used.
fn capitalize(label: &str) -> String {
    let Some(first) = label.chars().next() else {
        return String::new();
    };
    let title = match first {
        'a'..='z' => first.to_ascii_uppercase(),
        '\u{01c4}'..='\u{01c6}' => '\u{01c5}',
        '\u{01c7}'..='\u{01c9}' => '\u{01c8}',
        '\u{01ca}'..='\u{01cc}' => '\u{01cb}',
        '\u{01f1}'..='\u{01f3}' => '\u{01f2}',
        '\u{10d0}'..='\u{10fa}' | '\u{10fd}'..='\u{10ff}' => first,
        '\u{1f80}'..='\u{1f87}' | '\u{1f90}'..='\u{1f97}' | '\u{1fa0}'..='\u{1fa7}' => {
            char::from_u32(first as u32 + 8).expect("Greek titlecase character")
        }
        '\u{1fb3}' => '\u{1fbc}',
        '\u{1fc3}' => '\u{1fcc}',
        '\u{1ff3}' => '\u{1ffc}',
        c if c.is_ascii() => c,
        _ => {
            let upper = JStr::from(&label[..first.len_utf8()]).toUpperCase_en_US();
            let mut chars = char::decode_utf16(upper.as_units().iter().copied());
            match (chars.next(), chars.next()) {
                (Some(Ok(c)), None) => c,
                _ => first,
            }
        }
    };
    format!("{title}{}", &label[first.len_utf8()..])
}

fn textColumn(text: &str, width: usize) -> String {
    let pad = width.saturating_sub(text.encode_utf16().count());
    format!("{:pad$}{text}", "")
}

fn oneDecimal(value: f64) -> MeterResult<String> {
    static FORMAT: LazyLock<DoubleFormat<'static>> =
        LazyLock::new(|| DoubleFormat::parse("%.1f").expect("fixed progress format"));
    FORMAT
        .format(value)
        .map_err(|e| ProgressMeterError(3, format!("{}: {}", e.class, e.message)))
}

impl Default for ProgressMeter<'_> {
    fn default() -> Self {
        Self::new(Self::DEFAULT_SECONDS_BETWEEN_UPDATES).expect("positive default interval")
    }
}

impl<'a> ProgressMeter<'a> {
    pub const DEFAULT_SECONDS_BETWEEN_UPDATES: f64 = 10.0;
    pub const DEFAULT_RECORDS_BETWEEN_TIME_CHECKS: i64 = 1000;
    pub const DEFAULT_TIME_FUNCTION: fn() -> MeterResult<i64> = currentTimeMillis;
    pub const MILLISECONDS_PER_SECOND: i64 = 1000;
    pub const MILLISECONDS_PER_MINUTE: i64 = Self::MILLISECONDS_PER_SECOND * 60;
    pub const DEFAULT_RECORD_LABEL: &'static str = "records";

    pub fn new(secondsBetweenUpdates: f64) -> MeterResult<Self> {
        Self::with_disabled(secondsBetweenUpdates, false)
    }

    pub fn with_disabled(secondsBetweenUpdates: f64, disabled: bool) -> MeterResult<Self> {
        Self::with_time_function(secondsBetweenUpdates, Self::DEFAULT_TIME_FUNCTION, disabled)
    }

    pub(crate) fn validateSeconds(seconds: f64) -> MeterResult<()> {
        if !(seconds > 0.0) {
            return Err(ProgressMeterError(
                3,
                "java.lang.IllegalArgumentException: secondsBetweenUpdates must be > 0.0".into(),
            ));
        }
        Ok(())
    }

    pub fn with_time_function(
        seconds: f64,
        clock: impl FnMut() -> MeterResult<i64> + 'a,
        disabled: bool,
    ) -> MeterResult<Self> {
        Self::validateSeconds(seconds)?;
        Ok(Self {
            secondsBetweenUpdates: seconds,
            recordsBetweenTimeChecks: Self::DEFAULT_RECORDS_BETWEEN_TIME_CHECKS,
            numRecordsProcessed: 0,
            startTimeMs: 0,
            currentTimeMs: 0,
            lastPrintTimeMs: 0,
            currentLocus: CurrentLocus::Coordinates(None),
            numLoggerUpdates: 0,
            timeFunction: Box::new(clock),
            started: false,
            stopped: false,
            disabled,
            recordLabel: Self::DEFAULT_RECORD_LABEL.into(),
            logger: Box::new(|message| eprintln!("INFO  ProgressMeter - {message}")),
        })
    }

    pub fn setLogger(&mut self, logger: impl FnMut(&str) + 'a) {
        self.logger = Box::new(logger);
    }

    pub fn setRecordsBetweenTimeChecks(&mut self, recordsBetweenTimeChecks: i64) {
        self.recordsBetweenTimeChecks = recordsBetweenTimeChecks;
    }

    pub fn setRecordLabel<'s>(&mut self, label: impl Into<Option<&'s str>>) -> MeterResult<()> {
        self.recordLabel = label
            .into()
            .ok_or_else(|| {
                ProgressMeterError(
                    3,
                    "java.lang.IllegalArgumentException: Null object is not allowed here.".into(),
                )
            })?
            .to_owned();
        Ok(())
    }

    pub fn start(&mut self) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        validate(!self.started, "the progress meter has been started already")?;
        validate(!self.stopped, "the progress meter has been stopped already")?;
        self.started = true;
        (self.logger)("Starting traversal");
        self.printHeader();
        self.startTimeMs = (self.timeFunction)()?;
        self.currentTimeMs = self.startTimeMs;
        self.lastPrintTimeMs = self.startTimeMs;
        self.numRecordsProcessed = 0;
        self.numLoggerUpdates = 0;
        self.currentLocus = CurrentLocus::Coordinates(None);
        Ok(())
    }

    /// Resolve immutable coordinates only when a time check is due.
    pub fn update(&mut self, locus: impl FnOnce() -> MeterResult<Locus>) -> MeterResult<()> {
        self.advance(|| locus().map(CurrentLocus::Coordinates), None)
    }

    pub fn update_by(
        &mut self,
        locus: impl FnOnce() -> MeterResult<Locus>,
        recordCountIncrease: i64,
    ) -> MeterResult<()> {
        self.advance(
            || locus().map(CurrentLocus::Coordinates),
            Some(recordCountIncrease),
        )
    }

    pub fn update_locatable(
        &mut self,
        locus: impl Fn() -> MeterResult<Locus> + 'a,
    ) -> MeterResult<()> {
        self.advance(|| Ok(CurrentLocus::Locatable(Box::new(locus))), None)
    }

    pub fn update_locatable_by(
        &mut self,
        locus: impl Fn() -> MeterResult<Locus> + 'a,
        recordCountIncrease: i64,
    ) -> MeterResult<()> {
        self.advance(
            || Ok(CurrentLocus::Locatable(Box::new(locus))),
            Some(recordCountIncrease),
        )
    }

    fn advance(
        &mut self,
        locus: impl FnOnce() -> MeterResult<CurrentLocus<'a>>,
        increase: Option<i64>,
    ) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        self.requireActive()?;
        let old = self.numRecordsProcessed;
        self.numRecordsProcessed = old.wrapping_add(increase.unwrap_or(1));
        let interval = self.recordsBetweenTimeChecks;
        if interval == 0 {
            return Err(ProgressMeterError(
                3,
                "java.lang.ArithmeticException: / by zero".into(),
            ));
        }
        let poll = if increase.is_some() {
            old.wrapping_div(interval) != self.numRecordsProcessed.wrapping_div(interval)
        } else {
            self.numRecordsProcessed.wrapping_rem(interval) == 0
        };
        if poll {
            self.currentTimeMs = (self.timeFunction)()?;
            self.currentLocus = locus()?;
            if self.secondsSinceLastPrint() >= self.secondsBetweenUpdates {
                self.printProgress()?;
                self.lastPrintTimeMs = self.currentTimeMs;
            }
        }
        Ok(())
    }

    fn requireActive(&self) -> MeterResult<()> {
        validate(self.started, "the progress meter has not been started yet")?;
        validate(!self.stopped, "the progress meter has been stopped already")
    }

    pub fn stop(&mut self) -> MeterResult<()> {
        if self.disabled {
            return Ok(());
        }
        self.requireActive()?;
        self.stopped = true;
        self.currentTimeMs = (self.timeFunction)()?;
        self.printProgress()?;
        let minutes = oneDecimal(self.elapsedTimeInMinutes())?;
        (self.logger)(&format!(
            "Traversal complete. Processed {} total {} in {minutes} minutes.",
            self.numRecordsProcessed, self.recordLabel,
        ));
        Ok(())
    }

    fn printHeader(&mut self) {
        let label = capitalize(&self.recordLabel);
        (self.logger)(&format!(
            "{:>20}  {:>15}  {}  {}",
            "Current Locus",
            "Elapsed Minutes",
            textColumn(&format!("{label} Processed"), 20),
            textColumn(&format!("{label}/Minute"), 15),
        ));
    }

    fn printProgress(&mut self) -> MeterResult<()> {
        self.numLoggerUpdates = self.numLoggerUpdates.wrapping_add(1);
        let locus = textColumn(&self.currentLocusString()?, 20);
        let elapsed = oneDecimal(self.elapsedTimeInMinutes())?;
        let rate = oneDecimal(self.processingRate())?;
        (self.logger)(&format!(
            "{locus}  {elapsed:>15}  {:>20}  {rate:>15}",
            self.numRecordsProcessed,
        ));
        Ok(())
    }

    fn currentLocusString(&self) -> MeterResult<String> {
        fn render(locus: &Locus) -> String {
            match locus {
                Some((contig, start)) => format!("{contig}:{start}"),
                None => "unmapped".into(),
            }
        }
        match &self.currentLocus {
            CurrentLocus::Coordinates(value) => Ok(render(value)),
            CurrentLocus::Locatable(read) => Ok(render(&read()?)),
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
