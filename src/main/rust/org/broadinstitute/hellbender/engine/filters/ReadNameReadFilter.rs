//! ReadNameReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readNames: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-name",
        short: "",
        kind: "String",
        doc: "Keep only reads with this read name",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadNameReadFilter"),
                member: "readNames",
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
