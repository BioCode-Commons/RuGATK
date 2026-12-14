//! ReadStrandFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const keepOnlyReverse: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "keep-reverse-strand-only",
        short: "",
        kind: "Boolean",
        doc: "Keep only reads on the reverse strand",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadStrandFilter"),
                member: "keepOnlyReverse",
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
