#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    flow_hmer_helper::{self, FilterImpl},
    reference_types::HtsResult,
    sam_record_read::ReadData,
};

pub(crate) struct HmerQualitySymetricReadFilter;

#[cfg(feature = "htsjdk-jni")]
impl HmerQualitySymetricReadFilter {
    pub(crate) fn test(&self, read: &mut ReadData) -> HtsResult<bool> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        flow_hmer_helper::test(read, self).at_pending(read.env,Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.HmerQualitySymetricReadFilter", "test", "HmerQualitySymetricReadFilter.java", 22,
        ))
    }
}

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "jvm-free")]
impl HmerQualitySymetricReadFilter {
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let values = read.tryGetBaseQualities().map_err(|e| crate::failure::Failure(3, e.to_string()))?;
        helper::test_native(read, values.unwrap_or_default(), helper::isPalindrome)
    }
}
