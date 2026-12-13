//! ReadGroupReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readGroup: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "keep-read-group",
        short: "",
        kind: "String",
        doc: "The name of the read group to keep",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadGroupReadFilter"),
                member: "readGroup",
                default_value: "null",
                collection: false,
                primitive: false,
                optional: false,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };
