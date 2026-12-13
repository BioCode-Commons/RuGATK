//! ReadTagValueFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readFilterTagName: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-tag",
        short: "",
        kind: "String",
        doc: "Look for this tag in read",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadTagValueFilter"),
                member: "readFilterTagName",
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
pub(crate) const readFilterTagComp: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-tag-comp",
        short: "",
        kind: "Float",
        doc: "Compare value in tag to this value",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("ReadTagValueFilter"),
                member: "readFilterTagComp",
                default_value: "0.0",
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

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const readFilterTagOp: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "read-filter-tag-op", short: "", kind: "Operator",
    doc: "Compare value in tag to value with this operator. If T is the value in the tag, OP is the operation provided, and V is the value in read-filter-tag, then the read will pass the filter iff T OP V is true.",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: Some("ReadTagValueFilter"),
        member: "readFilterTagOp", default_value: "EQUAL", collection: false,
        primitive: false, optional: true, expand: false, advanced: false,
        mutex: &[], allowed: &["LESS", "LESS_OR_EQUAL", "GREATER", "GREATER_OR_EQUAL", "EQUAL", "NOT_EQUAL"],
    }),
};
