//! FragmentLengthReadFilter from GATK 4.7.0.0.
pub(crate) struct FragmentLengthReadFilter {
    pub minimum: i32,
    pub maximum: i32,
}

impl FragmentLengthReadFilter {
    pub fn test(&self, is_paired: bool, template_length: i32) -> bool {
        // Java Math.abs(Integer.MIN_VALUE) returns Integer.MIN_VALUE.
        let length = template_length.wrapping_abs();
        !is_paired || (length <= self.maximum && length >= self.minimum)
    }
}

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const maxFragmentLength: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "max-fragment-length",
        short: "",
        kind: "Integer",
        doc: "Maximum length of fragment (insert size)",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("FragmentLengthReadFilter"),
                member: "maxFragmentLength",
                default_value: "1000000",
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
pub(crate) const minFragmentLength: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "min-fragment-length",
        short: "",
        kind: "Integer",
        doc: "Minimum length of fragment (insert size)",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("FragmentLengthReadFilter"),
                member: "minFragmentLength",
                default_value: "0",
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
