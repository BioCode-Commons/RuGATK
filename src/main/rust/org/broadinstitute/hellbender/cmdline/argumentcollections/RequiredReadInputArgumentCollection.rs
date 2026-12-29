//! Required read inputs in the order bound by Barclay.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    joint_arguments::SourcePath,
    read_input_argument_collection::{ReadInputArgumentCollection, ReadInputArguments},
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub const INPUT: ArgumentSpec<'static> = ArgumentSpec::new("input", "I", false, true).required();

pub struct RequiredReadInputArgumentCollection<'a> {
    common: ReadInputArguments<'a>,
    readFilesNames: &'a [String],
    tags: &'a [Option<String>],
}

impl<'a> RequiredReadInputArgumentCollection<'a> {
    /// The required argument check belongs to the parser, before tool startup.
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            common: ReadInputArguments::new(args)?,
            readFilesNames: args.values(INPUT.name),
            tags: args.tags(INPUT.name),
        })
    }
}

impl ReadInputArgumentCollection for RequiredReadInputArgumentCollection<'_> {
    fn arguments(&self) -> &ReadInputArguments<'_> {
        &self.common
    }

    fn getReadPathSpecifiers(&self) -> impl ExactSizeIterator<Item = SourcePath<'_>> {
        self.readFilesNames
            .iter()
            .enumerate()
            .map(move |(i, raw)| SourcePath {
                raw,
                tag: self.tags.get(i).and_then(Option::as_deref),
            })
    }
}
