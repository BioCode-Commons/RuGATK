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

#[cfg(feature = "htsjdk-jni")]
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

#[cfg(feature = "htsjdk-jni")]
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
#[cfg(feature = "htsjdk-jni")]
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
        self.valid_hmer(values, hmerStartingOffset, hmerLength)
    }
}

#[allow(non_snake_case)]
impl FlowBasedTPAttributeValidReadFilter {
    #[cfg(feature = "jvm-free")]
    pub(crate) fn test_native(&self, read: &ruhtsjdk::htsjdk::samtools::SAMRecord) -> crate::failure::HtsResult<bool> {
        use crate::read_walker_native::flow_hmer_helper as helper;
        let Some(values) = helper::getValuesOfInterest(read)? else { return Ok(false) };
        helper::test_native(read, &values, |v, start, len| self.valid_hmer(v, start, len))
    }

    fn valid_hmer(&self, values: &[u8], hmerStartingOffset: usize, hmerLength: usize) -> crate::failure::HtsResult<bool> {
        #[cfg(not(feature = "htsjdk-jni"))]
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
