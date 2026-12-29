//! Optional text output shared by read, reference and variant counters.
#![allow(non_snake_case)]
use crate::failure::{Failure, HtsResult};
use crate::gatk_path::GATKPath;
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};
use std::fmt::Display;

pub const OUTPUT: ArgumentSpec<'static> = ArgumentSpec::new("output", "O", false, false);

#[derive(Default)]
pub struct OptionalTextOutputArgumentCollection<'a> {
    output: Option<&'a str>,
    bound: Option<GATKPath<'a>>,
}

impl<'a> OptionalTextOutputArgumentCollection<'a> {
    pub fn new(output: Option<&'a str>) -> Self {
        Self { output, bound: None }
    }

    /// Bind the tagged value at argument conversion. Filesystem access still
    /// occurs on traversal success, when the command has a result to write.
    pub fn fromArguments(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            output: crate::queryname_sam::scalarGATKPath(args, OUTPUT.name),
            bound: GATKPath::fromArguments(args, OUTPUT.name)?,
        })
    }

    pub fn getOutputPath(&self) -> Option<&'a str> {
        self.output
    }

    /// Each call replaces the previous contents.
    /// Preserve the original argument spelling for output failures.
    pub fn print(&self, value: impl Display) -> HtsResult<()> {
        let Some(raw) = self.getOutputPath() else { return Ok(()) };
        let unbound;
        let spec = match &self.bound {
            Some(path) => path,
            None => {
                unbound = GATKPath::new(raw)?;
                &unbound
            }
        };
        let path = spec.toPath()?;
        std::fs::write(path, value.to_string()).map_err(|_| Failure(2, spec.to_string()))
    }

    pub fn println(&self, value: impl Display) -> HtsResult<()> {
        self.print(format_args!("{value}\n"))
    }
}
