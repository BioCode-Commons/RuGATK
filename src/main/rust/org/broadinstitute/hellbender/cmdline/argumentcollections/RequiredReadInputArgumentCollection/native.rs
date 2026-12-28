//! A required collection owns the path specifiers in parser order. Its
//! unmodifiable view includes duplicate paths with distinct logical names.
#![allow(non_snake_case, non_upper_case_globals)]

use crate::{
    failure::{Failure, HtsResult},
    read_input_argument_collection_native::{
        collectPathSpecifiers, ReadInputArgumentCollection, ReadInputArguments, ReadPathSpecifier,
    },
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub const readFilesNames: ArgumentSpec<'static> =
    ArgumentSpec::new("input", "I", false, true).required().taggable();

pub struct RequiredReadInputArgumentCollection<'a> {
    readFilesNames: Vec<ReadPathSpecifier<'a>>,
    common: ReadInputArguments<'a>,
}

impl<'a> RequiredReadInputArgumentCollection<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        let inputs = collectPathSpecifiers(args, readFilesNames.name)?;
        if inputs.is_empty() {
            return Err(Failure(1, "Argument input was missing: Argument 'input' is required".into()));
        }
        Ok(Self { readFilesNames: inputs, common: ReadInputArguments::new(args)? })
    }
}

impl ReadInputArgumentCollection for RequiredReadInputArgumentCollection<'_> {
    fn arguments(&self) -> &ReadInputArguments<'_> { &self.common }
    fn getReadPathSpecifiers(&self) -> &[ReadPathSpecifier<'_>] { &self.readFilesNames }
}
