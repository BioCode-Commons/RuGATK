//! PlatformUnitReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const blackListedLanes: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "black-listed-lanes",
        short: "",
        kind: "String",
        doc: "Platform unit (PU) to filter out",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("PlatformUnitReadFilter"),
                member: "blackListedLanes",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: false,
                expand: true,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };
