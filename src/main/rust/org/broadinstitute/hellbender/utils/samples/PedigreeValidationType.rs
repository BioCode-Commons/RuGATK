//! Pedigree validation option on VariantEval.
#![allow(non_snake_case, clippy::upper_case_acronyms)]
use crate::failure::{Failure, HtsResult};
#[derive(PartialEq, Eq, Clone, Copy)]
pub(crate) enum PedigreeValidationType { STRICT, SILENT }
impl PedigreeValidationType {
    pub fn parse(value: Option<&str>) -> HtsResult<Self> {
        match value {
            Some("SILENT") => Ok(Self::SILENT),
            Some("STRICT") | None => Ok(Self::STRICT),
            Some(v) => Err(Failure(1, format!("Argument pedigreeValidationType has a bad value: {v}. '{v}' is not a valid value for PedigreeValidationType. Allowed values are Possible values: {{STRICT, SILENT}} "))),
        }
    }
}
