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
