//! Shared standard read filters in Mutect2Engine order.
#![allow(non_snake_case)]
pub(crate) fn makeStandardMutect2ReadFilters() -> &'static [&'static str] {
    &[
        "MappingQualityReadFilter",
        "MappingQualityAvailableReadFilter",
        "MappingQualityNotZeroReadFilter",
        "MappedReadFilter",
        "NotSecondaryAlignmentReadFilter",
        "NotDuplicateReadFilter",
        "PassesVendorQualityCheckReadFilter",
        "NonChimericOriginalAlignmentReadFilter",
        "NonZeroReferenceLengthAlignmentReadFilter",
        "ReadLengthReadFilter",
        "GoodCigarReadFilter",
        "WellformedReadFilter",
    ]
}

pub(crate) const READ_QUALITY_FILTER_THRESHOLD: i32 = 20;
pub(crate) const MIN_READ_LENGTH: i32 = 30;
