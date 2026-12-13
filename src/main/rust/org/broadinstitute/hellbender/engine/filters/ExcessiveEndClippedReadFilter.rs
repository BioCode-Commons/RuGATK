//! ExcessiveEndClippedReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxClippedBases: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "max-clipped-bases",
        short: "",
        kind: "Integer",
        doc: "Maximum number of clipped bases on either end of a given read",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ExcessiveEndClippedReadFilter"),
                member: "maxClippedBases",
                default_value: "1000",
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
