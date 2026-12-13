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

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    minimum: i32,
    one_end: bool,
) -> crate::reference_types::HtsResult<bool> {
    let mut aligned = 0i32;
    let mut blocks = 0;
    let mut previous_soft = false;
    for (op, len) in read.getCigarElements()? {
        let soft = op == "S";
        if soft && !previous_soft {
            blocks += 1
        } else if matches!(op.as_str(), "M" | "I" | "X" | "EQ") {
            aligned = aligned.wrapping_add(len);
        }
        previous_soft = soft;
    }
    Ok(aligned >= minimum || blocks < if one_end { 1 } else { 2 })
}
