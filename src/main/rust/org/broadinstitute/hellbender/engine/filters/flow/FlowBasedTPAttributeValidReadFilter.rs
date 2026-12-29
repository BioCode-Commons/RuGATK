//! FlowBasedTPAttributeValidReadFilter argument declarations for the GATK read filter descriptor.

pub(crate) struct FlowBasedTPAttributeValidReadFilter(pub(crate) i32);

impl Default for FlowBasedTPAttributeValidReadFilter {
    fn default() -> Self {
        Self(12)
    }
}

#[allow(non_snake_case)]
impl FlowBasedTPAttributeValidReadFilter {
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let Some(values) = helper::getValuesOfInterest(read)? else { return Ok(false) };
        helper::test_native(read, &values, |v, start, len| self.valid_hmer(v, start, len))
    }

    fn valid_hmer(&self, values: &[u8], hmerStartingOffset: usize, hmerLength: usize) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper;
        for i in 0..hmerLength {
            let targetValue = (flow_hmer_helper::valueAt(values, hmerStartingOffset + i)? as i8
                as i32)
                .wrapping_add(hmerLength as i32);
            if targetValue < 0 || targetValue > self.0 {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
