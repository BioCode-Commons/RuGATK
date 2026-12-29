//! DefaultGATKReadFilterArgumentCollection argument declarations for the GATK read filter descriptor.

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
