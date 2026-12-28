//! Optional scalar reference input. The tag distinguishes a literal file
//! named "null" from an untagged argument that clears the reference.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::{
    failure::HtsResult,
    gatk_path_native::GATKPath,
    reference_input_argument_collection_native::ReferenceInputArgumentCollection,
};
use rupicard_barclay::argparser::command_line_argument_parser::{ArgumentSpec, ParsedArguments};

pub const referenceInputPathSpecifier: ArgumentSpec<'static> =
    ArgumentSpec::new("reference", "R", false, false).taggable();

#[derive(Default)]
pub struct OptionalReferenceInputArgumentCollection<'a> {
    referenceInputPathSpecifier: Option<GATKPath<'a>>,
}

impl<'a> OptionalReferenceInputArgumentCollection<'a> {
    pub fn new(args: &'a ParsedArguments<'_>) -> HtsResult<Self> {
        Ok(Self {
            referenceInputPathSpecifier: GATKPath::scalar(args, referenceInputPathSpecifier.name)?,
        })
    }
}

impl ReferenceInputArgumentCollection for OptionalReferenceInputArgumentCollection<'_> {
    fn getReferenceSpecifier(&self) -> Option<&GATKPath<'_>> {
        self.referenceInputPathSpecifier.as_ref()
    }
}
