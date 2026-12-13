//! SoftClippedReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maximumSoftClippedRatio: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "max-soft-clipped-ratio", short: "", kind: "Double",
    doc: "Threshold ratio of soft clipped bases (anywhere in the cigar string) to total bases in read for read to be filtered.",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("SoftClippedReadFilter"),
        member: "maximumSoftClippedRatio", default_value: "null", collection: false,
        primitive: false, optional: true, expand: false, advanced: false,
        mutex: &["max-soft-clipped-leading-trailing-ratio"], allowed: &[],
    }),
};

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maximumLeadingTrailingSoftClippedRatio: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "max-soft-clipped-leading-trailing-ratio", short: "", kind: "Double",
    doc: "Threshold ratio of soft clipped bases (leading / trailing the cigar string) to total bases in read for read to be filtered.",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("SoftClippedReadFilter"),
        member: "maximumLeadingTrailingSoftClippedRatio", default_value: "null", collection: false,
        primitive: false, optional: true, expand: false, advanced: false,
        mutex: &["max-soft-clipped-ratio"], allowed: &[],
    }),
};
