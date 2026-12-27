use crate::help_constants::{DOC_CAT_COVERAGE_ANALYSIS, DOC_CAT_COVERAGE_ANALYSIS_SUMMARY};

pub struct CoverageAnalysisProgramGroup;

#[allow(non_snake_case)]
impl CoverageAnalysisProgramGroup {
    pub const fn getName() -> &'static str {
        DOC_CAT_COVERAGE_ANALYSIS
    }

    pub const fn getDescription() -> &'static str {
        DOC_CAT_COVERAGE_ANALYSIS_SUMMARY
    }
}
