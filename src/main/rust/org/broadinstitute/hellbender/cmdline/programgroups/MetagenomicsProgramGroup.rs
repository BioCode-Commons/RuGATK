use crate::help_constants::{DOC_CAT_METAGENOMICS, DOC_CAT_METAGENOMICS_SUMMARY};

pub struct MetagenomicsProgramGroup;

#[allow(non_snake_case)]
impl MetagenomicsProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_METAGENOMICS
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_METAGENOMICS_SUMMARY
    }
}
