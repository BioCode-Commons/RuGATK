//! OverclippedReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const minAlignedBases: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "filter-too-short",
        short: "",
        kind: "Integer",
        doc: "Minimum number of aligned bases",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("OverclippedReadFilter"),
                member: "minAlignedBases",
                default_value: "30",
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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const doNotRequireSoftClipsOnBothEnds: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "dont-require-soft-clips-both-ends", short: "", kind: "Boolean",
    doc: "Allow a read to be filtered out based on having only 1 soft-clipped block. By default, both ends must have a soft-clipped block, setting this flag requires only 1 soft-clipped block",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("OverclippedReadFilter"),
        member: "doNotRequireSoftClipsOnBothEnds", default_value: "false", collection: false,
        primitive: true, optional: true, expand: false, advanced: false,
        mutex: &[], allowed: &[],
    }),
};
