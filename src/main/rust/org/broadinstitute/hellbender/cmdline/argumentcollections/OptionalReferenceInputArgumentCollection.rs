//! Optional reference sequence specified by -R or --reference.
#![allow(non_snake_case)]
use crate::{
    failure::HtsResult,
    reference_input_argument_collection::{referenceSpecifier, ReferenceInputArgumentCollection},
};
use ruhtsjdk::htsjdk::io::HtsPath;
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec;

pub const REFERENCE: ArgumentSpec<'static> = ArgumentSpec::new("reference", "R", false, false);

#[derive(Default)]
pub struct OptionalReferenceInputArgumentCollection {
    referenceInputPathSpecifier: Option<HtsPath>,
}

impl OptionalReferenceInputArgumentCollection {
    pub fn new(raw: Option<&str>) -> HtsResult<Self> {
        Ok(Self {
            referenceInputPathSpecifier: referenceSpecifier(raw)?,
        })
    }
}

impl ReferenceInputArgumentCollection for OptionalReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&HtsPath> {
        self.referenceInputPathSpecifier.as_ref()
    }
}
