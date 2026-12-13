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

#[cfg(feature = "htsjdk-jni")]
pub(crate) fn test(
    read: &mut crate::sam_record_read::ReadData,
    all: Option<f64>,
    ends: Option<f64>,
) -> crate::reference_types::HtsResult<bool> {
    let elements = read.getCigarElements()?;
    let total = elements.iter().fold(0i32, |n, e| n.wrapping_add(e.1));
    let (count, threshold) = if let Some(t) = all {
        (
            elements
                .iter()
                .filter(|e| e.0 == "S")
                .fold(0i32, |n, e| n.wrapping_add(e.1)),
            t,
        )
    } else if let Some(t) = ends {
        if elements.is_empty() {
            return Ok(true);
        }
        let edge = |e: &(String, i32)| if e.0 == "S" { e.1 } else { 0 };
        let first = edge(&elements[0]);
        let last = if elements.len() > 1 {
            edge(elements.last().unwrap())
        } else {
            0
        };
        (first.wrapping_add(last), t)
    } else {
        return Err(crate::reference_types::Failure(2,"Must provide one of the following arguments: max-soft-clipped-ratio,max-soft-clipped-leading-trailing-ratio".into()));
    };
    Ok((if total == 0 {
        0.0
    } else {
        f64::from(count) / f64::from(total)
    }) <= threshold)
}
