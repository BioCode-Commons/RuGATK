//! ReadGroupHasFlowOrderReadFilter tests presence, not the contents of FO.
#[cfg(feature = "htsjdk-jni")]
use crate::{read_utils, reference_types::HtsResult, sam_record_read::ReadData};
#[cfg(feature = "htsjdk-jni")]
use jni::objects::JObject;

#[cfg(feature = "htsjdk-jni")]
const OWNER: &str =
    "org.broadinstitute.hellbender.engine.filters.flow.ReadGroupHasFlowOrderReadFilter";

/// Both the standalone and composite predicates share this warning state.
#[cfg(feature = "htsjdk-jni")]
#[derive(Default)]
pub(crate) struct ReadGroupHasFlowOrderReadFilter {
    warned: bool,
}

#[cfg(feature = "htsjdk-jni")]
impl ReadGroupHasFlowOrderReadFilter {
    pub(crate) fn test(&mut self, read: &mut ReadData, header: &JObject) -> HtsResult<bool> {
        // The adapter resolves the read's RG against the traversal header.
        // A missing RG tag or unknown ID produces a null group.
        let group = read_utils::getSAMReadGroupRecord(read, header)?;
        let result = !group.is_null()
            && !read
                .env
                .call_method(&group, "getFlowOrder", "()Ljava/lang/String;", &[])?
                .l()?
                .is_null();
        if !result && !self.warned {
            crate::logging_utils::log(
                read.env,
                OWNER,
                "warn",
                "at least one of  readgroup is missing or missing a flow order.",
            )?;
            self.warned = true;
        }
        Ok(result)
    }
}

#[cfg(feature = "jvm-free")]
static READ_GROUP_FILTERED: crate::one_shot_logger::OneShotLogger =
    crate::one_shot_logger::OneShotLogger::new("ReadGroupHasFlowOrderReadFilter");

#[cfg(feature = "jvm-free")]
pub(crate) fn test_native(
    group: Option<&ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord>,
    warn: bool,
) -> bool {
    let result = group.and_then(|rg| rg.getFlowOrder()).is_some();
    if !result {
        READ_GROUP_FILTERED.warn(warn, "at least one of  readgroup is missing or missing a flow order.");
    }
    result
}
