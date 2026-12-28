//! Local file copy and optional SHA-256 verification. The preview downloader
//! also supplies a stream and the expected length for a fixed public object.
#![allow(non_snake_case)]

use crate::failure::{DetailedFailure, Failure, HtsResult};
use crate::nio_file_copier_with_progress_meter_results::NioFileCopierWithProgressMeterResults;
use ruhtsjdk::htsjdk::samtools::util::DateParser;
use rupicard_jdk::java::{io::file, util::date};
use sha2::{Digest, Sha256};
use std::{
    collections::VecDeque,
    fs::File,
    io::{self, Read, Write},
    path::{Path, PathBuf},
    time::{Instant, SystemTime, UNIX_EPOCH},
};

const BUFFER_SIZE_BYTES: usize = 1024 * 1024;
const COPY_SPEED_HISTORY_SIZE: usize = 10;
const EXCEPTIONS: &str = "org.broadinstitute.hellbender.exceptions";
const LOGGER: &str = "NioFileCopierWithProgressMeter";

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Verbosity {
    SILENT,
    MINIMAL,
    MODERATE,
    VERBOSE,
}

impl Verbosity {
    pub fn isAbove(self, other: Self) -> bool {
        self > other
    }
}

#[cfg(feature = "preview-cloud-tools")]
type StreamProvider = fn(&Path) -> io::Result<(Box<dyn Read + Send>, i64)>;

pub struct NioFileCopierWithProgressMeter {
    source: PathBuf,
    #[cfg(feature = "preview-cloud-tools")]
    provider: Option<StreamProvider>,
    dest: PathBuf,
    overwriteExisting: bool,
    verbosity: Verbosity,
    srcFileSize: i64,
    srcFileSizeNumDigits: usize,
    checksum: String,
    checksumAlgorithm: String,
    messageDigest: Option<Sha256>,
    expectedChecksum: String,
    formatTimeRemainingAsTimestamp: bool,
    copyBuffer: Vec<u8>,
    progressPercentDisplayIncrement: f64,
    downloadBytesPerMilliSecond: VecDeque<f64>,
    copyComplete: bool,
    totalBytesRead: i64,
    progressBytesRead: i64,
    lastProgressValue: f64,
    lastProgressTime: Instant,
}

fn absolute(path: &Path) -> HtsResult<PathBuf> {
    if let Some(raw) = path.to_str() {
        if raw.split_once("://").is_some_and(|(prefix, _)| {
            !prefix.is_empty() && prefix.bytes().all(|c| c.is_ascii_alphanumeric() || b"+.-".contains(&c))
        }) {
            return Err(Failure(69, "NIO copy requires local paths".into()));
        }
        return file::absolute(path).map(PathBuf::from).map_err(ioFailure);
    }
    // Preserve the raw bytes of paths obtained through a directory stream.
    Ok(std::env::current_dir().map_err(ioFailure)?.join(path))
}

fn ioFailure(e: io::Error) -> Failure {
    Failure(1, format!("java.io.IOException: {e}"))
}

fn uri(path: &Path) -> String {
    file::path_uri(path).expect("copier paths are already absolute")
}

fn userError(kind: &str, message: String, cause: Option<String>) -> Failure {
    let mut detail = format!("{EXCEPTIONS}.UserException{kind}: {message}");
    if let Some(cause) = cause {
        detail.push_str("\nCaused by: ");
        detail.push_str(&cause);
    }
    DetailedFailure(2, message, Some(detail))
}

impl NioFileCopierWithProgressMeter {
    pub fn create(source: &Path, dest: &Path) -> HtsResult<Self> {
        Self::createWithOverwrite(source, dest, false)
    }

    pub fn createWithOverwrite(source: &Path, dest: &Path, overwriteExisting: bool) -> HtsResult<Self> {
        Self::createWithVerbosity(source, dest, overwriteExisting, Verbosity::MODERATE)
    }

    pub fn createWithVerbosity(
        source: &Path,
        dest: &Path,
        overwriteExisting: bool,
        verbosity: Verbosity,
    ) -> HtsResult<Self> {
        Self::fromSource(absolute(source)?, dest, overwriteExisting, verbosity)
    }

    // Keep the provider's URI and defer opening it until the destination
    // check in initiateCopy. Only the destination is a local file path.
    #[cfg(feature = "preview-cloud-tools")]
    pub(crate) fn createWithProvider(
        source: &Path,
        provider: StreamProvider,
        dest: &Path,
        overwriteExisting: bool,
    ) -> HtsResult<Self> {
        let mut copier = Self::fromSource(source.to_owned(), dest, overwriteExisting, Verbosity::MODERATE)?;
        copier.provider = Some(provider);
        Ok(copier)
    }

    fn fromSource(
        source: PathBuf,
        dest: &Path,
        overwriteExisting: bool,
        verbosity: Verbosity,
    ) -> HtsResult<Self> {
        Ok(Self {
            source,
            #[cfg(feature = "preview-cloud-tools")]
            provider: None,
            dest: absolute(dest)?,
            overwriteExisting,
            verbosity,
            srcFileSize: 0,
            srcFileSizeNumDigits: 0,
            checksum: String::new(),
            checksumAlgorithm: String::new(),
            messageDigest: None,
            expectedChecksum: String::new(),
            formatTimeRemainingAsTimestamp: true,
            copyBuffer: vec![0; BUFFER_SIZE_BYTES],
            progressPercentDisplayIncrement: 0.25,
            downloadBytesPerMilliSecond: VecDeque::with_capacity(COPY_SPEED_HISTORY_SIZE),
            copyComplete: false,
            totalBytesRead: 0,
            progressBytesRead: 0,
            lastProgressValue: 0.0,
            lastProgressTime: Instant::now(),
        })
    }

    pub fn getSource(&self) -> &Path {
        &self.source
    }

    fn sourceUri(&self) -> String {
        #[cfg(feature = "preview-cloud-tools")]
        if self.provider.is_some() {
            return self.source.display().to_string();
        }
        uri(&self.source)
    }

    pub fn getDest(&self) -> &Path {
        &self.dest
    }

    pub fn isCopyComplete(&self) -> bool {
        self.copyComplete
    }

    pub fn isOverwriteExisting(&self) -> bool {
        self.overwriteExisting
    }

    pub fn setOverwriteExisting(&mut self, value: bool) -> &mut Self {
        self.overwriteExisting = value;
        self
    }

    pub fn setChecksumAlgorithmAndExpectedChecksum(
        &mut self,
        algorithm: &str,
        expectedChecksum: &str,
    ) -> HtsResult<&mut Self> {
        match algorithm.to_ascii_uppercase().as_str() {
            "SHA-256" | "SHA256" | "2.16.840.1.101.3.4.2.1" | "OID.2.16.840.1.101.3.4.2.1" => {}
            "MD2" | "MD5" | "SHA" | "SHA1" | "SHA-1" | "SHA224" | "SHA-224" | "SHA384"
            | "SHA-384" | "SHA512" | "SHA-512" | "SHA512/224" | "SHA-512/224" | "SHA512/256"
            | "SHA-512/256" | "SHA3-224" | "SHA3-256" | "SHA3-384" | "SHA3-512" => {
                return Err(Failure(69, format!("NIO copy does not support {algorithm}")));
            }
            _ => {
                return Err(Failure(1, format!(
                    "java.lang.IllegalArgumentException: Provided checksum algorithm does not exist: {algorithm}\nCaused by: java.security.NoSuchAlgorithmException: {algorithm} MessageDigest not available"
                )));
            }
        }
        self.messageDigest = Some(Sha256::new());
        self.checksumAlgorithm = algorithm.to_owned();
        self.expectedChecksum = expectedChecksum.to_owned();
        Ok(self)
    }

    pub fn setFormatTimeRemainingAsTimestamp(&mut self) -> &mut Self {
        self.formatTimeRemainingAsTimestamp = true;
        self
    }

    pub fn setFormatTimeRemainingAsWords(&mut self) -> &mut Self {
        self.formatTimeRemainingAsTimestamp = false;
        self
    }

    pub fn getVerbosity(&self) -> Verbosity {
        self.verbosity
    }

    pub fn setVerbosity(&mut self, verbosity: Verbosity) -> &mut Self {
        self.verbosity = verbosity;
        self
    }

    fn updateMessageDigest(&mut self, startIndex: usize, endIndex: usize) {
        if let Some(digest) = self.messageDigest.as_mut() {
            digest.update(&self.copyBuffer[startIndex..endIndex]);
        }
    }

    fn calculateChecksumFromMessageDigest(&mut self) {
        if let Some(digest) = self.messageDigest.as_mut() {
            self.checksum = format!("{:X}", digest.finalize_reset());
        }
    }

    fn isSilent(&self) -> bool {
        #[cfg(feature = "preview-cloud-tools")]
        if self.provider.is_some() && !crate::command_line_program_native::infoEnabled() {
            return true;
        }
        self.verbosity == Verbosity::SILENT
    }

    fn warnEnabled(&self) -> bool {
        #[cfg(feature = "preview-cloud-tools")]
        if self.provider.is_some() {
            return crate::command_line_program_native::warnEnabled();
        }
        !self.isSilent()
    }

    fn formatMillisecondsTime(&self, time_ms: i64) -> String {
        let t = SimpleTimeFormatter::new(time_ms);
        if self.formatTimeRemainingAsTimestamp {
            t.asTime()
        } else {
            t.asWords()
        }
    }

    fn getRemainingDuration(&self, totalBytesRead: i64, bytesPerMillisecond: f64) -> i64 {
        ((self.srcFileSize - totalBytesRead) as f64 / bytesPerMillisecond) as i64
    }

    fn logProgress(&self, progressValue: f64, totalBytesRead: i64, bytesPerMillisecond: f64) {
        if !self.verbosity.isAbove(Verbosity::MINIMAL) {
            return;
        }
        let remaining = self.getRemainingDuration(totalBytesRead, bytesPerMillisecond);
        let time = self.formatMillisecondsTime(remaining);
        let kbps = bytesPerMillisecond / 1024.0 * 1000.0;
        let speed = if kbps.is_infinite() { "Infinity".to_owned() } else { format!("{kbps:.2}") };
        if self.verbosity == Verbosity::VERBOSE {
            let digits = self.srcFileSizeNumDigits;
            let display = byteCountToDisplaySize(totalBytesRead);
            let end = completionTime(remaining);
            eprintln!("INFO  {LOGGER} -     Transfer:  {progressValue:.2}% complete ({totalBytesRead:digits$} bytes; {display:>6}).  Est. time remaining: {time} (Complete time: {end}) (@{speed} kbps)");
        } else {
            eprintln!("INFO  {LOGGER} -     Transfer:  {progressValue:.2}% complete.  Est. time remaining: {time} (@{speed} kbps)");
        }
    }

    fn updateCopyProgress(&mut self, bytesRead: usize) {
        if self.isSilent() {
            // A quiet stream still needs the exact byte count for the length check.
            #[cfg(feature = "preview-cloud-tools")]
            if self.provider.is_some() {
                self.totalBytesRead += bytesRead as i64;
            }
            return;
        }
        self.totalBytesRead += bytesRead as i64;
        self.progressBytesRead += bytesRead as i64;
        let rawProgressValuePercent = (self.totalBytesRead as f64 / self.srcFileSize as f64) * 100.0;
        let increment = self.progressPercentDisplayIncrement;
        let progressValue = increment * (rawProgressValuePercent / increment).abs().floor();
        if progressValue != self.lastProgressValue {
            let now = Instant::now();
            let dt_ms = (now - self.lastProgressTime).as_millis();
            // The Java implementation permits +Infinity for a sub-millisecond chunk.
            let bytesPerMs = self.progressBytesRead as f64 / dt_ms as f64;
            self.lastProgressTime = now;
            if self.downloadBytesPerMilliSecond.len() == COPY_SPEED_HISTORY_SIZE {
                self.downloadBytesPerMilliSecond.pop_front();
            }
            self.downloadBytesPerMilliSecond.push_back(bytesPerMs);
            self.logProgress(progressValue, self.totalBytesRead, average(&self.downloadBytesPerMilliSecond));
            self.lastProgressValue = progressValue;
            self.progressBytesRead = 0;
        }
    }

    fn determineProgessDisplayIncrement(&mut self, fileSize: i64) {
        const MB: i64 = 1024 * 1024;
        const GB: i64 = 1024 * MB;
        self.progressPercentDisplayIncrement = if fileSize >= 100 * GB {
            0.1
        } else if fileSize >= 10 * GB {
            0.25
        } else if fileSize >= 5 * GB {
            0.5
        } else if fileSize >= GB {
            1.0
        } else if fileSize >= 100 * MB {
            5.0
        } else if fileSize >= MB {
            10.0
        } else {
            25.0
        };
    }

    fn copyError(&self, path: Option<&Path>, error: io::Error) -> Failure {
        let text = error.to_string();
        let reason = text.split(" (os error ").next().unwrap_or(&text);
        let cause = if let Some(path) = path {
            let path = path.display();
            match error.kind() {
                io::ErrorKind::NotFound => format!("java.nio.file.NoSuchFileException: {path}"),
                io::ErrorKind::PermissionDenied => format!("java.nio.file.AccessDeniedException: {path}"),
                _ => format!("java.nio.file.FileSystemException: {path}: {reason}"),
            }
        } else {
            format!("java.io.IOException: {reason}")
        };
        userError("", format!("Could not copy file: {} -> {}", self.sourceUri(), uri(&self.dest)), Some(cause))
    }

    fn doCopy(&mut self) -> HtsResult<()> {
        #[cfg(feature = "preview-cloud-tools")]
        if let Some(open) = self.provider {
            let (input, size) = open(&self.source).map_err(|e| self.copyError(None, e))?;
            let output = File::options().write(true).create(true).truncate(true)
                .create_new(!self.overwriteExisting).open(&self.dest)
                .map_err(|e| self.copyError(Some(&self.dest), e))?;
            self.srcFileSize = size;
            return self.copyStream(input, output);
        }
        let input = File::open(&self.source).map_err(|e| self.copyError(Some(&self.source), e))?;
        let output = File::create(&self.dest).map_err(|e| self.copyError(Some(&self.dest), e))?;
        self.srcFileSize = std::fs::metadata(&self.source)
            .map_err(|e| self.copyError(Some(&self.source), e))?.len() as i64;
        self.copyStream(input, output)
    }

    fn copyStream(&mut self, mut input: impl Read, mut output: File) -> HtsResult<()> {
        let size = self.srcFileSize as f64;
        #[cfg(target_arch = "x86_64")]
        let logarithm = rupicard_jdk::java::lang::math::log10_with_reciprocal(
            size, crate::math_utils_native::reciprocalEstimate,
        );
        #[cfg(not(target_arch = "x86_64"))]
        let logarithm = size.log10();
        self.srcFileSizeNumDigits = logarithm.ceil() as usize;
        self.determineProgessDisplayIncrement(self.srcFileSize);
        if !self.isSilent() {
            eprintln!("INFO  {LOGGER} - Initiating copy from {} to {}", self.sourceUri(), uri(&self.dest));
            eprintln!("INFO  {LOGGER} - File size: {} bytes ({}).", self.srcFileSize, byteCountToDisplaySize(self.srcFileSize));
            eprintln!("INFO  {LOGGER} - Please wait.  This could take a while...");
        }
        loop {
            let bytesRead = match input.read(&mut self.copyBuffer) {
                Ok(0) => break,
                Ok(n) => n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(self.copyError(None, e)),
            };
            output.write_all(&self.copyBuffer[..bytesRead]).map_err(|e| self.copyError(None, e))?;
            self.updateMessageDigest(0, bytesRead);
            self.updateCopyProgress(bytesRead);
        }
        #[cfg(feature = "preview-cloud-tools")]
        if self.provider.is_some() && self.totalBytesRead != self.srcFileSize {
            return Err(self.copyError(None, io::Error::new(io::ErrorKind::UnexpectedEof,
                format!("Expected {} bytes, received {}", self.srcFileSize, self.totalBytesRead))));
        }
        self.calculateChecksumFromMessageDigest();
        output.flush().map_err(|e| self.copyError(None, e))
    }

    pub fn initiateCopy(&mut self) -> HtsResult<NioFileCopierWithProgressMeterResults> {
        if self.copyComplete {
            return Err(Failure(1, format!(
                "{EXCEPTIONS}.GATKException: Attempted multiple file copies.  NioFileCopierWithProgressMeter can copy a file only once!"
            )));
        }
        if self.dest.exists() {
            if !self.isOverwriteExisting() {
                return Err(userError("$CouldNotCreateOutputFile", format!(
                    "Couldn't write file {} because Download aborted!  Output data sources file already exists!",
                    uri(&self.dest)
                ), None));
            }
            if self.warnEnabled() {
                eprintln!("WARN  {LOGGER} - Destination already exists.  Overwriting file at location: {}", uri(&self.dest));
            }
        }
        let start = Instant::now();
        self.lastProgressTime = start;
        self.doCopy()?;
        if !self.isSilent() {
            eprintln!("INFO  {LOGGER} - Download Complete! - Total elapsed time: {}s", start.elapsed().as_secs());
        }
        self.copyComplete = true;
        Ok(NioFileCopierWithProgressMeterResults::new(
            self.source.clone(),
            self.dest.clone(),
            self.srcFileSize,
            self.messageDigest.is_some(),
            self.checksum.clone(),
            self.checksumAlgorithm.clone(),
            self.expectedChecksum.clone(),
        ))
    }
}

fn byteCountToDisplaySize(bytes: i64) -> String {
    for (power, unit) in [(60, "EB"), (50, "PB"), (40, "TB"), (30, "GB"), (20, "MB"), (10, "KB")] {
        if bytes >> power != 0 {
            return format!("{} {unit}", bytes >> power);
        }
    }
    format!("{bytes} bytes")
}

// DoubleStream.average uses compensated summation and a plain sum for infinities.
fn average(values: &VecDeque<f64>) -> f64 {
    let (mut sum, mut correction, mut plain) = (0.0, 0.0, 0.0);
    for &x in values {
        let y = x - correction;
        let t = sum + y;
        correction = (t - sum) - y;
        sum = t;
        plain += x;
    }
    let result: f64 = sum - correction;
    if result.is_nan() && plain.is_infinite() {
        plain
    } else {
        result / values.len() as f64
    }
}

fn completionTime(remaining_ms: i64) -> String {
    let now = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default();
    let nanos = now.as_nanos() as i128 + i128::from(remaining_ms) * 1_000_000;
    let seconds = nanos.div_euclid(1_000_000_000) as i64;
    let frac = nanos.rem_euclid(1_000_000_000);
    let local = seconds + i64::from(date::local_offset_seconds(seconds));
    let mut stamp = DateParser::getIsoDate(local * 1000);
    stamp.truncate(stamp.len() - 4); // DateParser's ".ccZ" is replaced with LocalDateTime precision.
    if frac != 0 {
        let mut digits = format!(".{frac:09}");
        while digits.ends_with("000") {
            digits.truncate(digits.len() - 3);
        }
        stamp.push_str(&digits);
    } else if stamp.ends_with(":00") {
        stamp.truncate(stamp.len() - 3);
    }
    stamp
}

struct SimpleTimeFormatter {
    days: i64,
    hours: i64,
    minutes: i64,
    seconds: i64,
    millis: i64,
}

impl SimpleTimeFormatter {
    fn new(mut remainder: i64) -> Self {
        // At exactly one unit GATK still prints the value in the smaller unit.
        let mut formatTimeHelper = |unit| {
            let count = if remainder > unit { remainder / unit } else { 0 };
            remainder -= count * unit;
            count
        };
        Self {
            days: formatTimeHelper(86_400_000),
            hours: formatTimeHelper(3_600_000),
            minutes: formatTimeHelper(60_000),
            seconds: formatTimeHelper(1000),
            millis: remainder,
        }
    }

    fn asWords(&self) -> String {
        let Self { days, hours, minutes, seconds, millis } = *self;
        let s = |n| if n == 1 { "" } else { "s" };
        if days > 0 {
            format!("{days} day{}, {hours:02} hour{}, {minutes:02} minute{}, {seconds:2}.{millis:03} seconds", s(days), s(hours), s(minutes))
        } else if hours > 0 {
            format!("{hours:02} hour{}, {minutes:02} minute{}, {seconds:02}.{millis:03} seconds", s(hours), s(minutes))
        } else if minutes > 0 {
            format!("{minutes:02} minute{}, {seconds:02}.{millis:03} seconds", s(minutes))
        } else if seconds > 0 {
            format!("{seconds:02}.{millis:03} seconds")
        } else {
            format!("0.{millis:03} seconds")
        }
    }

    fn asTime(&self) -> String {
        let Self { days, hours, minutes, seconds, millis } = *self;
        if days > 0 {
            format!("{days}:{hours:02}:{minutes:02}:{seconds:02}.{millis:03}")
        } else if hours > 0 {
            format!("{hours:02}:{minutes:02}:{seconds:02}.{millis:03}")
        } else if minutes > 0 {
            format!("{minutes:02}:{seconds:02}.{millis:03}")
        } else {
            format!("{seconds:02}.{millis:03}")
        }
    }
}
