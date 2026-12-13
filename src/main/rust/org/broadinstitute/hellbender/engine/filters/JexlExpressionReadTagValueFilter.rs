//! JexlExpressionReadTagValueFilter argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const filterExpressions: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter-expression",
        short: "",
        kind: "String",
        doc: "One or more JEXL expressions used to filter",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: Some("JexlExpressionReadTagValueFilter"),
                member: "filterExpressions",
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
