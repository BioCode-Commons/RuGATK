//! Ordered, short-circuiting composite built by WellformedFlowBasedReadFilter.setHeader.
#![allow(non_snake_case)]
#[cfg(feature = "htsjdk-jni")]
use crate::{
    flow_based_t_p_attribute_valid_read_filter::FlowBasedTPAttributeValidReadFilter,
    flow_tp_symmetric_filter::FlowBasedTPAttributeSymetricReadFilter,
    hmer_quality_symmetric_filter::HmerQualitySymetricReadFilter,
    read_group_has_flow_order_read_filter::ReadGroupHasFlowOrderReadFilter,
    read_walker::source::Header,
    reference_types::HtsResult,
    sam_record_read::ReadData,
};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::JObject;

#[cfg(feature = "htsjdk-jni")]
pub(crate) struct WellformedFlowBasedReadFilter<'a, 'j> {
    header: &'a Header,
    sam_header: &'a JObject<'j>,
    flow_order: &'a mut ReadGroupHasFlowOrderReadFilter,
}

#[cfg(feature = "htsjdk-jni")]
impl<'a, 'j> WellformedFlowBasedReadFilter<'a, 'j> {
    pub(crate) fn createFilter(
        header: &'a Header,
        sam_header: &'a JObject<'j>,
        flow_order: &'a mut ReadGroupHasFlowOrderReadFilter,
    ) -> Self {
        Self { header, sam_header, flow_order }
    }

    pub(crate) fn test(&mut self, read: &mut ReadData) -> HtsResult<bool> {
        // ReadFilterLibrary's embedded TP filter has its own default maxHmer.
        // A command-line setting only applies to the separate plugin instance.
        Ok(crate::wellformed_read_filter::test(read, self.header)?
            && self.flow_order.test(read, self.sam_header)?
            && HmerQualitySymetricReadFilter.test(read)?
            && FlowBasedTPAttributeValidReadFilter::default().test(read)?
            && FlowBasedTPAttributeSymetricReadFilter.test(read)?)
    }
}

#[cfg(feature = "jvm-free")]
pub(crate) fn test_native(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    check_header: impl FnOnce() -> crate::failure::HtsResult<bool>,
) -> crate::failure::HtsResult<bool> {
    use crate::read_walker_native::{
        hmer_quality::HmerQualitySymetricReadFilter, tp_valid::FlowBasedTPAttributeValidReadFilter,
        tp_symmetric::FlowBasedTPAttributeSymetricReadFilter,
    };
    Ok(check_header()?
        && HmerQualitySymetricReadFilter.test_native(read)?
        && FlowBasedTPAttributeValidReadFilter::default().test_native(read)?
        && FlowBasedTPAttributeSymetricReadFilter.test_native(read)?)
}
