//! GATK 4.7.0.0 Spark properties and local worker selection.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use rupicard_jdk::java::lang::{double, integer::parseInt, j_str::JStr};
use std::{borrow::Cow, thread};

pub const MANDATORY_PROPERTIES: &[(&str, &str)] = &[
    ("spark.serializer", "org.apache.spark.serializer.KryoSerializer"),
    ("spark.kryo.registrator", crate::gatk_registrator::GATKRegistrator::CLASS_NAME),
    ("spark.hadoop.fs.file.impl", "org.broadinstitute.hellbender.engine.spark.NonChecksumLocalFileSystem"),
];
pub const DEFAULT_PROPERTIES: &[(&str, &str)] = &[
    ("spark.kryoserializer.buffer.max", "512m"),
    ("spark.driver.maxResultSize", "0"),
    ("spark.driver.userClassPathFirst", "true"),
    ("spark.io.compression.codec", "lzf"),
    ("spark.executor.memoryOverhead", "600"),
];

pub struct SparkConf<'a> {
    appName: &'a str,
    master: &'a str,
    suggested: &'a [(&'a str, &'a str)],
    overrides: &'a [(&'a str, &'a str)],
}

fn lookup<'a>(entries: &[(&str, &'a str)], key: &str) -> Option<&'a str> {
    entries.iter().rev().find(|(k, _)| *k == key).map(|p| p.1)
}

impl<'a> SparkConf<'a> {
    /// Resolve the last applicable setter without copying the property list:
    /// app/master, suggested setIfMissing, mandatory, then explicit --conf.
    pub fn get(&self, key: &str) -> Option<&'a str> {
        lookup(self.overrides, key)
            .or_else(|| lookup(MANDATORY_PROPERTIES, key))
            .or_else(|| match key {
                "spark.app.name" => Some(self.appName),
                "spark.master" => Some(self.master),
                _ => lookup(self.suggested, key),
            })
    }
}

pub(crate) struct LocalSparkContext {
    pub(crate) workers: usize,
    pub(crate) maxTaskFailures: i32,
    pub(crate) javaSerializer: bool,
}

pub struct SparkContextFactory;

impl SparkContextFactory {
    pub fn setupSparkConf<'a>(
        appName: &'a str,
        master: &'a str,
        suggested: &'a [(&'a str, &'a str)],
        overrides: &'a [(&'a str, &'a str)],
    ) -> SparkConf<'a> {
        SparkConf { appName, master, suggested, overrides }
    }

    pub(crate) fn determineDefaultSparkMaster() -> HtsResult<Cow<'static, str>> {
        let Some(raw) = std::env::var_os("GATK_TEST_SPARK_CORES") else {
            return Ok(Cow::Borrowed("local[*]"));
        };
        // Accessing DEFAULT_SPARK_MASTER initializes SparkContextFactory
        // while the launcher constructs the command via reflection.
        let invalid = |detail: &str| Failure(3, format!(
            "java.lang.RuntimeException: java.lang.reflect.InvocationTargetException\n\
             Caused by: java.lang.reflect.InvocationTargetException\n\
             Caused by: java.lang.ExceptionInInitializerError\n\
             Caused by: org.broadinstitute.hellbender.exceptions.UserException: \
             Illegal number of cores specified in GATK_TEST_SPARK_CORES. {detail}"
        ));
        let n = parseInt(&JStr::from(raw.to_string_lossy().as_ref()))
            .map_err(|_| invalid("Positive integers only"))?;
        if n <= 0 {
            return Err(invalid("Number of cores must be positive"));
        }
        Ok(Cow::Owned(format!("local[{n}]")))
    }

    pub(crate) fn getSparkContext(
        appName: &str,
        overrides: &[(&str, &str)],
        master: &str,
    ) -> HtsResult<LocalSparkContext> {
        let conf = Self::setupSparkConf(appName, master, DEFAULT_PROPERTIES, overrides);
        let mut javaSerializer = false;
        for &(key, value) in overrides {
            match key {
                "spark.app.name" | "spark.master" | "spark.ui.enabled" => (),
                "spark.memory.fraction" => {
                    // Native collectors stream records and have no Spark block cache.
                    // Spark still validates the configured fraction before running a job.
                    let raw = value.trim_matches(|c: char| c <= '\u{20}');
                    let fraction = double::parseDouble(&JStr::from(raw)).map_err(|_| {
                        let reason = if raw.is_empty() {
                            "empty String".to_owned()
                        } else {
                            format!("For input string: \"{raw}\"")
                        };
                        Failure(3, format!(
                            "java.lang.NumberFormatException: Illegal value for config key {key}: {reason}"
                        ))
                    })?;
                    // Spark's two comparisons let NaN reach the allocation check.
                    if fraction < 0.0 || fraction > 1.0 {
                        return Err(Failure(3, format!(
                            "java.lang.IllegalArgumentException: {key} should be between 0 and 1 (was '{}').",
                            double::toString(fraction)
                        )));
                    }
                    // No signed-long heap size can give even one byte in this case.
                    if (fraction * i64::MAX as f64) as i64 == 0 {
                        return Err(Failure(3,
                            "java.lang.IllegalArgumentException: requirement failed: onHeapExecutionMemory must be > 0".into()
                        ));
                    }
                }
                "spark.serializer" if value == "org.apache.spark.serializer.JavaSerializer" => {
                    javaSerializer = true;
                }
                k if !k.starts_with("spark.") => (),
                k if lookup(MANDATORY_PROPERTIES, k) == Some(value)
                    || lookup(DEFAULT_PROPERTIES, k) == Some(value) => (),
                "spark.driver.maxResultSize" => {
                    // Spark checks the serialized task payload only for positive limits.
                    // Never silently ignore such a limit on the local execution path.
                    if Self::parseDriverResultSize(value)? > 0 {
                        return Err(Failure(69, format!("Unsupported local Spark property: {key}")));
                    }
                }
                "spark.serializer" => return Err(Failure(69, format!("Unsupported Spark serializer: {value}"))),
                _ => return Err(Failure(69, format!("Unsupported local Spark property: {key}"))),
            }
        }
        let (workers, maxTaskFailures) = Self::localWorkers(conf.get("spark.master").unwrap_or(master))?;
        Ok(LocalSparkContext { workers, javaSerializer, maxTaskFailures })
    }

    /// Only collectors that account for serialized results can take a positive limit.
    pub(crate) fn takeMetricsResultSize(properties: &mut Vec<(&str, &str)>) -> HtsResult<Option<u64>> {
        let Some(pos) = properties.iter().position(|p| p.0 == "spark.driver.maxResultSize") else {
            return Ok(None);
        };
        let limit = Self::parseDriverResultSize(properties.remove(pos).1)?;
        Ok((limit > 0).then_some(limit as u64))
    }

    // Spark's ConfigHelpers takes the sign before JavaUtils trims the
    // magnitude. ByteUnit scales whole binary units, rejecting overflow.
    fn parseDriverResultSize(raw: &str) -> HtsResult<i64> {
        let (negative, magnitude) = match raw.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, raw),
        };
        let normalized = magnitude.trim_matches(|c: char| c <= ' ').to_lowercase();
        let text = normalized.as_str();
        let invalid = |reason: String| Failure(3, format!(
            "java.lang.NumberFormatException: Size must be specified as bytes (b), kibibytes (k), \
             mebibytes (m), gibibytes (g), tebibytes (t), or pebibytes(p). E.g. 50b, 100k, or 250m.\n{reason}"
        ));
        let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
        let letters = |s: &str| s.bytes().all(|b| b.is_ascii_lowercase());
        let n = digits(text);
        let (whole, suffix) = text.split_at(n);
        if n > 0 {
            if let Some(tail) = suffix.strip_prefix('.') {
                let end = digits(tail);
                if end > 0 && letters(&tail[end..]) {
                    let fraction = &text[..n + 1 + end];
                    return Err(invalid(format!("Fractional values are not supported. Input was: {fraction}")));
                }
            }
        }
        if whole.is_empty() || !letters(suffix) {
            return Err(invalid(format!("Failed to parse byte string: {magnitude}")));
        }
        let value = whole.parse::<i64>()
            .map_err(|_| invalid(format!("For input string: \"{whole}\"")))?;
        let (bits, unit) = match suffix {
            "" | "b" => (0, "BYTE"),
            "k" | "kb" => (10, "KiB"),
            "m" | "mb" => (20, "MiB"),
            "g" | "gb" => (30, "GiB"),
            "t" | "tb" => (40, "TiB"),
            "p" | "pb" => (50, "PiB"),
            _ => return Err(invalid(format!("Invalid suffix: \"{suffix}\""))),
        };
        let bytes = value.checked_mul(1_i64 << bits).ok_or_else(|| Failure(3, format!(
            "java.lang.IllegalArgumentException: Conversion of {value} exceeds Long.MAX_VALUE in {unit}. \
             Try a larger unit (e.g. MiB instead of KiB)"
        )))?;
        Ok(if negative { -bytes } else { bytes })
    }

    fn localWorkers(master: &str) -> HtsResult<(usize, i32)> {
        if master == "local" {
            return Ok((1, 1));
        }
        if !master.starts_with("local[") {
            return Err(Failure(69, "Only local Spark execution is supported.".into()));
        }
        let invalid = || Failure(3, format!(
            "org.apache.spark.SparkException: Could not parse Master URL: '{master}'"
        ));
        let spec = master.strip_prefix("local[")
            .and_then(|s| s.strip_suffix(']')).ok_or_else(invalid)?;
        let (cores, retries) = spec.split_once(',').map_or((spec, None), |(c, r)| (c, Some(r)));
        let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
        if (cores != "*" && !digits(cores)) || retries.is_some_and(|s| !digits(s)) {
            return Err(invalid());
        }
        let number = |s: &str| s.parse::<i32>().map_err(|_| Failure(3,
            format!("java.lang.NumberFormatException: For input string: \"{s}\"")));
        let workers = if cores == "*" {
            thread::available_parallelism().map_or(1, usize::from)
        } else {
            number(cores)? as usize
        };
        // local[N,F] permits the same successful local pipeline as local[N].
        // Validate F, without replaying failed file writes in this process.
        let maxTaskFailures = retries.map(number).transpose()?.unwrap_or(1);
        if workers == 0 {
            return Err(Failure(3, "org.apache.spark.SparkException: Asked to run locally with 0 threads".into()));
        }
        Ok((workers, maxTaskFailures))
    }
}
