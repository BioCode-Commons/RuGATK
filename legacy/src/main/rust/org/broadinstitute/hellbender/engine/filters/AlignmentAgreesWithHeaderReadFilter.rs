use crate::{read_walker::source::Header, reference_types::HtsResult, sam_record_read::ReadData};

pub(crate) fn test(read: &mut ReadData, header: &Header) -> HtsResult<bool> {
    crate::read_utils::alignmentAgreesWithHeader(header, read)
}
