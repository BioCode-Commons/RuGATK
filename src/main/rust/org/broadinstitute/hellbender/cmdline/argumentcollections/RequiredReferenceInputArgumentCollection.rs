//! Required reference sequence specified by -R or --reference.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    reference_input_argument_collection::{referenceSpecifier, ReferenceInputArgumentCollection},
};
use ruhtsjdk::htsjdk::io::HtsPath;
use rupicard_barclay::argparser::command_line_argument_parser::ArgumentSpec;

pub const REFERENCE: ArgumentSpec<'static> =
    crate::optional_reference_input_argument_collection::REFERENCE.required();

pub struct RequiredReferenceInputArgumentCollection {
    referenceInputPathSpecifier: HtsPath,
}

impl RequiredReferenceInputArgumentCollection {
    pub fn new(raw: Option<&str>) -> HtsResult<Self> {
        let referenceInputPathSpecifier = referenceSpecifier(raw)?.ok_or_else(|| {
            Failure(1, "Argument reference was missing: Argument 'reference' is required".into())
        })?;
        Ok(Self { referenceInputPathSpecifier })
    }
}

impl ReferenceInputArgumentCollection for RequiredReferenceInputArgumentCollection {
    fn getReferenceSpecifier(&self) -> Option<&HtsPath> {
        Some(&self.referenceInputPathSpecifier)
    }
}
