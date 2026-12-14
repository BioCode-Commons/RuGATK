//! ReadLengthReadFilter from GATK 4.7.0.0.
pub(crate) struct ReadLengthReadFilter {
    pub minimum: i32,
    pub maximum: i32,
}

impl ReadLengthReadFilter {
    pub fn test(&self, read_length: i32) -> bool {
        read_length >= self.minimum && read_length <= self.maximum
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxReadLength: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "max-read-length",
        short: "",
        kind: "Integer",
        doc: "Keep only reads with length at most equal to the specified value",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadLengthReadFilter"),
                member: "maxReadLength",
                default_value: "null",
                collection: false,
                primitive: false,
                optional: false,
                expand: false,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const minReadLength: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "min-read-length",
        short: "",
        kind: "Integer",
        doc: "Keep only reads with length at least equal to the specified value",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadLengthReadFilter"),
                member: "minReadLength",
                default_value: "1",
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
