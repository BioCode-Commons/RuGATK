//! Local SparkCommandLineProgram lifecycle. There is no process-wide JVM context.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    spark_command_line_argument_collection::SparkCommandLineArgumentCollection,
    spark_context_factory::{LocalSparkContext, SparkContextFactory},
    variant_walker::native::user,
};
use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

pub(crate) const SPARK_PROGRAM_NAME_LONG_NAME: &str = "program-name";

pub(crate) struct SparkCommandLineProgram<'a> {
    programName: Option<&'a str>,
    className: &'a str,
    sparkArgs: SparkCommandLineArgumentCollection<'a>,
}

impl<'a> SparkCommandLineProgram<'a> {
    pub(crate) fn new(className: &'a str, args: &'a ParsedArguments<'_>) -> Self {
        Self {
            programName: args.get(SPARK_PROGRAM_NAME_LONG_NAME),
            className,
            sparkArgs: SparkCommandLineArgumentCollection::new(args),
        }
    }

    fn getProgramName(&self) -> &str {
        self.programName.unwrap_or(self.className)
    }

    fn setSparkVerbosity(&self, toolVerbosity: &str) -> HtsResult<()> {
        let level = self.sparkArgs.getSparkVerbosity(toolVerbosity);
        if !["ALL", "DEBUG", "ERROR", "WARN", "INFO", "OFF", "FATAL", "TRACE"]
            .iter().any(|v| v.eq_ignore_ascii_case(level))
        {
            return Err(Failure(3,format!("java.lang.IllegalArgumentException: requirement failed: Supplied level {level} did not match one of: ALL,DEBUG,ERROR,WARN,INFO,OFF,FATAL,TRACE")));
        }
        Ok(())
    }

    pub(crate) fn doWork<T>(
        &self,
        args: &ParsedArguments<'_>,
        runPipeline: impl FnOnce(&LocalSparkContext) -> HtsResult<T>,
    ) -> HtsResult<T> {
        self.doWorkWithProperties(args, |_| Ok(()), |context, ()| runPipeline(context))
    }

    /// Local tools that implement individual Spark settings can consume
    /// them after parsing. The usual validation still covers all other keys.
    pub(crate) fn doWorkWithProperties<T, C>(
        &self,
        args: &ParsedArguments<'_>,
        configure: impl FnOnce(&mut Vec<(&'a str, &'a str)>) -> HtsResult<C>,
        runPipeline: impl FnOnce(&LocalSparkContext, C) -> HtsResult<T>,
    ) -> HtsResult<T> {
        let defaultMaster = SparkContextFactory::determineDefaultSparkMaster()?;
        let mut overrides = self.sparkArgs.getSparkProperties()?;
        let settings = configure(&mut overrides)?;
        let context = SparkContextFactory::getSparkContext(
            self.getProgramName(),
            &overrides,
            self.sparkArgs.getSparkMaster(&defaultMaster),
        )?;
        self.setSparkVerbosity(args.get("verbosity").unwrap_or("INFO"))?;
        // Disq broadcasts non-serializable traversal parameters only
        // for interval-restricted input. Whole-file reads need no broadcast.
        if context.javaSerializer
            && (!args.values("intervals").is_empty() || !args.values("exclude-intervals").is_empty())
        {
            if let Some(path) = args.get("input") {
                return Err(user(format!("Failed to load reads from {path}\n Caused by:org.disq_bio.disq.HtsjdkReadsTraversalParameters")));
            }
        }
        // Each local context is scoped to a single pipeline and released
        // on either return path, including failures.
        runPipeline(&context, settings)
    }
}
