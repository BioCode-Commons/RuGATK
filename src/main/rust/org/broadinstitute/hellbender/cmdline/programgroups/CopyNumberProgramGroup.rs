use crate::help_constants::{DOC_CAT_CNV, DOC_CAT_CNV_SUMMARY};

pub struct CopyNumberProgramGroup;

#[allow(non_snake_case)]
impl CopyNumberProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_CNV
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_CNV_SUMMARY
    }
}
