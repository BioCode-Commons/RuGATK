//! Local Spark arguments corresponding to SparkCommandLineArgumentCollection.java.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::standard_argument_definitions::SPARK_PROPERTY_NAME;
use rupicard_barclay::argparser::command_line_argument_parser::{
    ArgumentSpec as Spec, ParsedArguments,
};

pub(crate) const SPARK_MASTER_LONG_NAME: &str = "spark-master";
pub(crate) const SPARK_VERBOSITY_LONG_NAME: &str = "spark-verbosity";
pub(crate) const ARGUMENTS: &[Spec<'static>] = &[
    Spec::new(SPARK_MASTER_LONG_NAME, "", false, false),
    Spec::new(SPARK_VERBOSITY_LONG_NAME, "", false, false),
    Spec::new(SPARK_PROPERTY_NAME, "", false, true),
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
            sparkProperties: args.values(SPARK_PROPERTY_NAME),
            sparkVerbosity: args.get(SPARK_VERBOSITY_LONG_NAME).filter(|&value| value != "null"),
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

    pub(crate) fn getSparkMaster<'v>(&'v self, default: &'v str) -> &'v str {
        self.sparkMaster.unwrap_or(default)
    }

    pub(crate) fn getSparkVerbosity<'v>(&'v self, toolVerbosity: &'v str) -> &'v str {
        self.sparkVerbosity.unwrap_or(match toolVerbosity {
            "WARNING" => "WARN",
            other => other,
        })
    }
}
