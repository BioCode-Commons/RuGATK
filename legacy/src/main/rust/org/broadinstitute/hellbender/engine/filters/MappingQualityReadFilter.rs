//! MappingQualityReadFilter from GATK 4.7.0.0.
pub(crate) struct MappingQualityReadFilter {
    pub minimum: i32,
    pub maximum: Option<i32>,
}

impl MappingQualityReadFilter {
    pub fn test(&self, mapping_quality: u8) -> bool {
        let quality = i32::from(mapping_quality);
        quality >= self.minimum && self.maximum.is_none_or(|maximum| quality <= maximum)
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const minMappingQualityScore: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "minimum-mapping-quality",
        short: "",
        kind: "Integer",
        doc: "Minimum mapping quality to keep (inclusive)",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("MappingQualityReadFilter"),
                member: "minMappingQualityScore",
                default_value: "10",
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
pub(crate) const maxMappingQualityScore: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "maximum-mapping-quality",
        short: "",
        kind: "Integer",
        doc: "Maximum mapping quality to keep (inclusive)",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("MappingQualityReadFilter"),
                member: "maxMappingQualityScore",
                default_value: "null",
                collection: false,
                primitive: false,
                optional: true,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };
