//! Local Spark arguments corresponding to SparkCommandLineArgumentCollection.java.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) const SPARK_MASTER_LONG_NAME: &str = "spark-master";
pub(crate) const SPARK_VERBOSITY_LONG_NAME: &str = "spark-verbosity";
pub(crate) const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new(SPARK_MASTER_LONG_NAME, "", false, false),
    Spec::new(SPARK_VERBOSITY_LONG_NAME, "", false, false),
    Spec::new("conf", "", false, true),
];

pub(crate) struct SparkCommandLineArgumentCollection<'a> {
    sparkMaster: Option<&'a str>,
    sparkProperties: &'a [String],
    sparkVerbosity: Option<&'a str>,
}

impl<'a> SparkCommandLineArgumentCollection<'a> {
    pub(crate) fn new(args: &'a ParsedArguments<'_>) -> Self {
        Self {
            sparkMaster: args.get(SPARK_MASTER_LONG_NAME),
            sparkProperties: args.values("conf"),
            sparkVerbosity: args.get(SPARK_VERBOSITY_LONG_NAME),
        }
    }

    pub(crate) fn getSparkProperties(&self) -> HtsResult<Vec<(&'a str, &'a str)>> {
        // As for LinkedHashMap, a repeated key replaces the value but
        // keeps its first position. String.split("=") drops trailing empties.
        let mut entries: Vec<(&str, &str)> = Vec::with_capacity(self.sparkProperties.len());
        for property in self.sparkProperties {
            let (key, value) = property.trim_end_matches('=').split_once('=')
                .filter(|(k, v)| !k.is_empty() && !v.is_empty() && !v.contains('='))
                .ok_or_else(|| Failure(1, format!(
                    "Argument conf has a bad value: {property}. Expected a value of the form spark.property.name=value"
                )))?;
            if let Some(entry) = entries.iter_mut().find(|x| x.0 == key) {
                entry.1 = value;
            } else {
                entries.push((key, value));
            }
        }
        Ok(entries)
    }

    pub(crate) fn getSparkMaster(&self) -> &'a str {
        self.sparkMaster.unwrap_or("local[*]")
    }

    pub(crate) fn getSparkVerbosity<'v>(&'v self, toolVerbosity: &'v str) -> &'v str {
        self.sparkVerbosity.unwrap_or(match toolVerbosity {
            "WARNING" => "WARN",
            other => other,
        })
    }

    pub(crate) fn localSettings(&self, args: &ParsedArguments<'_>) -> HtsResult<(&'a str, bool)> {
        let mut master = self.getSparkMaster();
        let mut javaSerializer = false;
        for (key, value) in self.getSparkProperties()? {
            match key {
                "spark.master" => master = value,
                "spark.serializer" => match value {
                    "org.apache.spark.serializer.KryoSerializer" => (),
                    "org.apache.spark.serializer.JavaSerializer" => javaSerializer = true,
                    _ => {
                        return Err(Failure(
                            69,
                            format!("Unsupported Spark serializer: {value}"),
                        ))
                    }
                },
                "spark.ui.enabled" | "spark.app.name" => (),
                k if !k.starts_with("spark.") => (),
                _ => {
                    return Err(Failure(
                        69,
                        format!("Unsupported local Spark property: {key}"),
                    ))
                }
            }
        }
        let level = self.getSparkVerbosity(args.get("verbosity").unwrap_or("INFO"));
        if ![
            "ALL", "DEBUG", "ERROR", "WARN", "INFO", "OFF", "FATAL", "TRACE",
        ]
        .iter()
        .any(|v| v.eq_ignore_ascii_case(level))
        {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: requirement failed: Supplied level {level} did not match one of: ALL,DEBUG,ERROR,WARN,INFO,OFF,FATAL,TRACE")));
        }
        // Disq broadcasts non-serializable traversal parameters only
        // for interval-restricted input. Whole-file reads need no broadcast.
        if javaSerializer && (args.has("intervals") || args.has("exclude-intervals")) {
            if let Some(path) = args.get("input") {
                return Err(user(format!("Failed to load reads from {path}\n Caused by:org.disq_bio.disq.HtsjdkReadsTraversalParameters")));
            }
        }
        Ok((master, javaSerializer))
    }
}
