pub(crate) struct HmerQualitySymetricReadFilter;

impl HmerQualitySymetricReadFilter {
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let values = read.tryGetBaseQualities().map_err(|e| crate::failure::Failure(3, e.to_string()))?;
        helper::test_native(read, values.unwrap_or_default(), helper::isPalindrome)
    }
}
