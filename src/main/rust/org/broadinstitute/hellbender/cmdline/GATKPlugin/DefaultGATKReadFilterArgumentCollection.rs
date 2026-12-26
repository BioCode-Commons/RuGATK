//! DefaultGATKReadFilterArgumentCollection argument declarations for the GATK read filter descriptor.

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const userEnabledReadFilterNames: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "read-filter",
        short: "RF",
        kind: "String",
        doc: "Read filters to be applied before analysis",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: None,
                member: "userEnabledReadFilterNames",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: true,
                expand: true,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const userEnabledInvertedReadFilterNames: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "inverted-read-filter", short: "XRF", kind: "String",
    doc: "Inverted (with flipped acceptance/failure conditions) read filters applied before analysis (after regular read filters).",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: None,
        member: "userEnabledInvertedReadFilterNames", default_value: "null", collection: true,
        primitive: false, optional: true, expand: true, advanced: false,
        mutex: &[], allowed: &[],
    }),
};

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const userDisabledReadFilterNames: crate::command_line_program::Argument =
    crate::command_line_program::Argument {
        name: "disable-read-filter",
        short: "DF",
        kind: "String",
        doc: "Read filters to be disabled before analysis",
        cardinality: crate::command_line_program::Cardinality::ReadFilter(
            crate::command_line_program::ReadFilterField {
                owner: None,
                member: "userDisabledReadFilterNames",
                default_value: "null",
                collection: true,
                primitive: false,
                optional: true,
                expand: true,
                advanced: false,
                mutex: &[],
                allowed: &[],
            },
        ),
    };

#[cfg(feature = "htsjdk-jni")]
#[allow(non_upper_case_globals)]
pub(crate) const disableToolDefaultReadFilters: crate::command_line_program::Argument = crate::command_line_program::Argument {
    name: "disable-tool-default-read-filters", short: "disable-tool-default-read-filters", kind: "Boolean",
    doc: "Disable all tool default read filters (WARNING: many tools will not function correctly without their default read filters on)",
    cardinality: crate::command_line_program::Cardinality::ReadFilter(crate::command_line_program::ReadFilterField {
        owner: None,
        member: "disableToolDefaultReadFilters", default_value: "false", collection: false,
        primitive: true, optional: true, expand: false, advanced: true,
        mutex: &[], allowed: &[],
    }),
};

#[cfg(feature = "jvm-free")]
mod native {
    use crate::gatk_read_filter_argument_collection::GATKReadFilterArgumentCollection;
    use crate::read_filter_argument_definitions::*;
    use rupicard_barclay::argparser::command_line_argument_parser::ParsedArguments;

    impl GATKReadFilterArgumentCollection for ParsedArguments<'_> {
        fn getUserEnabledReadFilterNames(&self) -> &[String] {
            self.values(READ_FILTER_LONG_NAME)
        }
        fn getUserEnabledInvertedReadFilterNames(&self) -> &[String] {
            self.values(INVERTED_READ_FILTER_LONG_NAME)
        }
        fn getUserDisabledReadFilterNames(&self) -> &[String] {
            self.values(DISABLE_READ_FILTER_LONG_NAME)
        }
        fn getDisableToolDefaultReadFilters(&self) -> bool {
            self.get(DISABLE_TOOL_DEFAULT_READ_FILTERS) == Some("true")
        }
    }
}
