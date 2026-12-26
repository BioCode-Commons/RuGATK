//! MateDistantReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "jvm-free")]
pub(crate) fn test(read: &ruhtsjdk::htsjdk::samtools::SAMRecord, distance: i32) -> bool {
    read.getAlignmentStart().wrapping_sub(read.getMateAlignmentStart()).wrapping_abs() >= distance
        || read.getReferenceName() != read.getMateReferenceName()
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const mateTooDistantLength: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "mate-too-distant-length",
        short: "",
        kind: "Integer",
        doc: "Minimum start location difference at which mapped mates are considered distant",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("MateDistantReadFilter"),
                member: "mateTooDistantLength",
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
