//! SampleReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const samplesToKeep: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "sample",
        short: "sample",
        kind: "String",
        doc: "The name of the sample(s) to keep, filtering out all others",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("SampleReadFilter"),
                member: "samplesToKeep",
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
