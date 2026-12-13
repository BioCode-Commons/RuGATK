//! IntervalOverlapReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const intervalStrings: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "keep-intervals",
        short: "",
        kind: "String",
        doc: "One or more genomic intervals to keep",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("IntervalOverlapReadFilter"),
                member: "intervalStrings",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: false,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };
