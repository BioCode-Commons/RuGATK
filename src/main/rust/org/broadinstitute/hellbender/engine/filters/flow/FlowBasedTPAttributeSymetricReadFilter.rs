pub(crate) struct FlowBasedTPAttributeSymetricReadFilter;

impl FlowBasedTPAttributeSymetricReadFilter {
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let Some(values) = helper::getValuesOfInterest(read)? else { return Ok(false) };
        helper::test_native(read, &values, helper::isPalindrome)
    }
}
