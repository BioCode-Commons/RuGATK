//! PlatformReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const PLFilterNames: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "platform-filter-name",
        short: "",
        kind: "String",
        doc: "Platform attribute (PL) to match",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("PlatformReadFilter"),
                member: "PLFilterNames",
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
