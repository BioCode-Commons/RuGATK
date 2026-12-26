//! PlatformUnitReadFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "jvm-free")]
pub(crate) fn test<'a>(
    read: &ruhtsjdk::htsjdk::samtools::SAMRecord,
    lanes: &std::collections::HashSet<&str>,
    unit_from_header: impl FnOnce() -> crate::failure::HtsResult<Option<&'a str>>,
) -> crate::failure::HtsResult<bool> {
    use crate::failure::Failure;
    use ruhtsjdk::htsjdk::samtools::{SAMTag, SAMTagValue};
    // Read-level PU overrides the header, including the empty string.
    match read.getAttribute(SAMTag::PU).map_err(|e| Failure(3, e.to_string()))? {
        Some(SAMTagValue::String(value)) => Ok(!lanes.contains(value.as_str())),
        Some(_) => Err(Failure(69, "Non-string SAM PU attributes are unsupported".into())),
        None => Ok(unit_from_header()?.is_none_or(|unit| !lanes.contains(unit))),
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const blackListedLanes: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "black-listed-lanes",
        short: "",
        kind: "String",
        doc: "Platform unit (PU) to filter out",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("PlatformUnitReadFilter"),
                member: "blackListedLanes",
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
