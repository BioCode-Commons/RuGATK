//! ReadGroupHasFlowOrderReadFilter tests presence, not the contents of FO.
use crate::{read_utils, reference_types::HtsResult, sam_record_read::ReadData};
use jni::objects::JObject;

const OWNER: &str =
    "org.broadinstitute.hellbender.engine.filters.flow.ReadGroupHasFlowOrderReadFilter";

/// Both the standalone and composite predicates share this warning state.
#[derive(Default)]
pub(crate) struct ReadGroupHasFlowOrderReadFilter {
    warned: bool,
}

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
