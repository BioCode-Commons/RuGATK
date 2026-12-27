use crate::help_constants::{DOC_CAT_SV_DISCOVERY, DOC_CAT_SV_DISCOVERY_SUMMARY};

pub struct StructuralVariantDiscoveryProgramGroup;

#[allow(non_snake_case)]
impl StructuralVariantDiscoveryProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_SV_DISCOVERY
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_SV_DISCOVERY_SUMMARY
    }
}
