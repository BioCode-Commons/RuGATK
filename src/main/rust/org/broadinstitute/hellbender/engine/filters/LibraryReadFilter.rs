//! LibraryReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const libraryToKeep: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "library",
        short: "library",
        kind: "String",
        doc: "Name of the library to keep",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("LibraryReadFilter"),
                member: "libraryToKeep",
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
