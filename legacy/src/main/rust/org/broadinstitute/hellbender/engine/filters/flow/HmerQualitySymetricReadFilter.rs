#![allow(non_snake_case)]
use crate::{
    flow_hmer_helper::{self, FilterImpl},
    reference_types::HtsResult,
    sam_record_read::ReadData,
};

pub(crate) struct HmerQualitySymetricReadFilter;

impl HmerQualitySymetricReadFilter {
    pub(crate) fn test(&self, read: &mut ReadData) -> HtsResult<bool> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        flow_hmer_helper::test(read, self).at_pending(read.env,Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.HmerQualitySymetricReadFilter", "test", "HmerQualitySymetricReadFilter.java", 22,
        ))
    }
}

impl FilterImpl for HmerQualitySymetricReadFilter {
    fn getValuesOfInterest(&self, read: &mut ReadData) -> HtsResult<Option<Vec<u8>>> {
        Ok(Some(read.getBaseQualitiesNoCopy()?))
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
