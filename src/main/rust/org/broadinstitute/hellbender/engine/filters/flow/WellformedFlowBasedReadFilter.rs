//! Ordered, short-circuiting composite built by WellformedFlowBasedReadFilter.setHeader.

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
