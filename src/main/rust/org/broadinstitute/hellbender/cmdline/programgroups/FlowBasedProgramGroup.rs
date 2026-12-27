use crate::help_constants::{DOC_CAT_SHORT_FLOW_BASED, DOC_CAT_SHORT_FLOW_BASED_SUMMARY};

pub struct FlowBasedProgramGroup;

#[allow(non_snake_case)]
impl FlowBasedProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_SHORT_FLOW_BASED
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_SHORT_FLOW_BASED_SUMMARY
    }
}
