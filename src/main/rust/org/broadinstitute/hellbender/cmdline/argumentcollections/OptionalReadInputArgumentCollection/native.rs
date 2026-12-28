//! Bound inputs for walkers that accept zero or more read files. The joint
//! argument parser retains its separate borrowed view until startup.
#![allow(non_snake_case)]

use crate::{
    failure::HtsResult,
    read_input_argument_collection_native::{
        collectPathSpecifiers, ReadInputArgumentCollection, ReadInputArguments, ReadPathSpecifier,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub const INPUT: ArgumentSpec<'static> =
    ArgumentSpec::new("input", "I", false, true).taggable();

pub struct OptionalReadInputArgumentCollection<'a> {
    readInputNames: Vec<ReadPathSpecifier<'a>>,
    common: ReadInputArguments<'a>,
}

impl<'a> OptionalReadInputArgumentCollection<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            readInputNames: collectPathSpecifiers(args, INPUT.name)?,
            common: ReadInputArguments::new(args)?,
        })
    }

    /// The reader owns these paths beyond initial argument validation.
    /// Move the original URI objects, preserving order and duplicates.
    #[cfg(all(feature = "gkl-bgzf", not(feature = "htsjdk-jni")))]
    pub(crate) fn intoSources(self) -> Vec<ruhtsjdk::htsjdk::io::HtsPath> {
        self.readInputNames.into_iter().map(|input| input.path).collect()
    }
}

impl ReadInputArgumentCollection for OptionalReadInputArgumentCollection<'_> {
    fn arguments(&self) -> &ReadInputArguments<'_> { &self.common }
    fn getReadPathSpecifiers(&self) -> &[ReadPathSpecifier<'_>] { &self.readInputNames }
}
