use crate::help_constants::{
    DOC_CAT_SHORT_VARIANT_DISCOVERY, DOC_CAT_SHORT_VARIANT_DISCOVERY_SUMMARY,
};

pub struct ShortVariantDiscoveryProgramGroup;

#[allow(non_snake_case)]
impl ShortVariantDiscoveryProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_SHORT_VARIANT_DISCOVERY
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_SHORT_VARIANT_DISCOVERY_SUMMARY
    }
}
