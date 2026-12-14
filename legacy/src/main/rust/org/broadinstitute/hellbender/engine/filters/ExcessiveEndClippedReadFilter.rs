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

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    maximum: i32,
) -> crate::reference_types::HtsResult<bool> {
    let cigar = read.getCigarElements()?;
    let left = cigar
        .iter()
        .take_while(|e| matches!(e.0.as_str(), "S" | "H"))
        .fold(0i32, |n, e| n.wrapping_add(e.1));
    let right = cigar
        .iter()
        .rev()
        .take_while(|e| matches!(e.0.as_str(), "S" | "H"))
        .fold(0i32, |n, e| n.wrapping_add(e.1));
    Ok(left <= maximum && right <= maximum)
}
