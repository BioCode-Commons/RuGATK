//! FlowBasedTPAttributeValidReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxHmer: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-max-hmer",
        short: "",
        kind: "Integer",
        doc: "maxHmer to use for testing in the filter",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("FlowBasedTPAttributeValidReadFilter"),
                member: "maxHmer",
                default_value: "12",
                collection: false,
                primitive: true,
                optional: true,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

use crate::{
    flow_hmer_helper::{self, FilterImpl},
    reference_types::HtsResult,
    sam_record_read::ReadData,
};

pub(crate) struct FlowBasedTPAttributeValidReadFilter(pub(crate) i32);

impl Default for FlowBasedTPAttributeValidReadFilter {
    fn default() -> Self {
        Self(12)
    }
}

impl FlowBasedTPAttributeValidReadFilter {
    pub(crate) fn test(&self, read: &mut ReadData) -> HtsResult<bool> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        flow_hmer_helper::test(read, self).at_pending(read.env, Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeValidReadFilter",
            "test", "FlowBasedTPAttributeValidReadFilter.java", 28,
        ))
    }
}

#[allow(non_snake_case)]
impl FilterImpl for FlowBasedTPAttributeValidReadFilter {
    fn getValuesOfInterest(&self, read: &mut ReadData) -> HtsResult<Option<Vec<u8>>> {
        use crate::java_stack_trace::{AtJavaSite, Site};
        read.getAttributeAsByteArray("tp").at_pending(read.env, Site::new(
            "org.broadinstitute.hellbender.engine.filters.flow.FlowBasedTPAttributeValidReadFilter",
            "getValuesOfInterest", "FlowBasedTPAttributeValidReadFilter.java", 33,
        ))
    }

    fn testHmer(
        &self,
        values: &[u8],
        hmerStartingOffset: usize,
        hmerLength: usize,
    ) -> HtsResult<bool> {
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
