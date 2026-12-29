//! Optional interval arguments retain CLI order and defer file expansion.
#![allow(non_snake_case)]

use crate::standard_argument_definitions::{INTERVALS_LONG_NAME, INTERVALS_SHORT_NAME};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

#[derive(Default)]
pub struct OptionalIntervalArgumentCollection<'a> {
    intervalStrings: Vec<&'a str>,
}

impl<'a> OptionalIntervalArgumentCollection<'a> {
    pub const INTERVALS: ArgumentSpec<'static> =
        ArgumentSpec::new(INTERVALS_LONG_NAME, INTERVALS_SHORT_NAME, false, true)
            .suppress_file_expansion();

    pub fn new(args: &'a ParsedArguments<'_>) -> Self {
        let values = args.values(INTERVALS_LONG_NAME);
        let mut result = Self { intervalStrings: Vec::with_capacity(values.len()) };
        for value in values {
            result.addToIntervalStrings(value);
        }
        result
    }

    pub fn getIntervalStrings(&self) -> &[&'a str] {
        &self.intervalStrings
    }

    pub fn addToIntervalStrings(&mut self, newInterval: &'a str) {
        self.intervalStrings.push(newInterval);
    }

    // Parsing consumes the collection, so a subsequent append is impossible.
    pub(crate) fn intoIntervalStrings(self) -> Vec<&'a str> {
        self.intervalStrings
    }
}
