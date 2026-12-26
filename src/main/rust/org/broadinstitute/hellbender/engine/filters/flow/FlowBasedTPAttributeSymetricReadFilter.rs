#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    flow_hmer_helper::{self, FilterImpl},
    reference_types::HtsResult,
    sam_record_read::ReadData,
};

pub(crate) struct FlowBasedTPAttributeSymetricReadFilter;

#[cfg(feature = "htsjdk-jni")]
impl FlowBasedTPAttributeSymetricReadFilter {
    pub(crate) fn test(&self, read: &mut ReadData) -> HtsResult<bool> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        flow_hmer_helper::test(read, self).at_pending(read.env,Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeSymetricReadFilter", "test", "FlowBasedTPAttributeSymetricReadFilter.java", 24,
        ))
    }
}

#[cfg(feature = "htsjdk-jni")]
impl FilterImpl for FlowBasedTPAttributeSymetricReadFilter {
    fn getValuesOfInterest(&self, read: &mut ReadData) -> HtsResult<Option<Vec<u8>>> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        read.getAttributeAsByteArray("tp").at_pending(read.env, Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeSymetricReadFilter",
            "getValuesOfInterest", "FlowBasedTPAttributeSymetricReadFilter.java", 29,
        ))
    }

    fn testHmer(
        &self,
        values: &[u8],
        hmerStartingOffset: usize,
        hmerLength: usize,
    ) -> HtsResult<bool> {
        flow_hmer_helper::isPalindrome(values, hmerStartingOffset, hmerLength)
    }
}

#[cfg(feature = "jvm-free")]
impl FlowBasedTPAttributeSymetricReadFilter {
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let Some(values) = helper::getValuesOfInterest(read)? else { return Ok(false) };
        helper::test_native(read, &values, helper::isPalindrome)
    }
}
