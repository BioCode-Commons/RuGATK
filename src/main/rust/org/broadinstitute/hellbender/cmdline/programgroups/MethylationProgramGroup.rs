use crate::help_constants::{DOC_CAT_METHYLATION_DISCOVERY, DOC_CAT_METHYLATION_DISCOVERY_SUMMARY};

pub struct MethylationProgramGroup;

#[allow(non_snake_case)]
impl MethylationProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_METHYLATION_DISCOVERY
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_METHYLATION_DISCOVERY_SUMMARY
    }
}
