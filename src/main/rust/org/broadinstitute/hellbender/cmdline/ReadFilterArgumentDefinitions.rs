//! Names shared by the read filter argument collection and individual filters.
#![allow(dead_code)]

pub(crate) const READ_FILTER_LONG_NAME: &str = "read-filter";
pub(crate) const INVERTED_READ_FILTER_LONG_NAME: &str = "inverted-read-filter";
pub(crate) const DISABLE_READ_FILTER_LONG_NAME: &str = "disable-read-filter";
pub(crate) const DISABLE_TOOL_DEFAULT_READ_FILTERS: &str = "disable-tool-default-read-filters";
pub(crate) const READ_FILTER_SHORT_NAME: &str = "RF";
pub(crate) const INVERTED_READ_FILTER_SHORT_NAME: &str = "XRF";
pub(crate) const DISABLE_READ_FILTER_SHORT_NAME: &str = "DF";
pub(crate) const AMBIGUOUS_FILTER_FRACTION_NAME: &str = "ambig-filter-frac";
pub(crate) const AMBIGUOUS_FILTER_BASES_NAME: &str = "ambig-filter-bases";
pub(crate) const MAX_FRAGMENT_LENGTH_NAME: &str = "max-fragment-length";
pub(crate) const MIN_FRAGMENT_LENGTH_NAME: &str = "min-fragment-length";
pub(crate) const LIBRARY_NAME: &str = "library";
pub(crate) const MINIMUM_MAPPING_QUALITY_NAME: &str = "minimum-mapping-quality";
pub(crate) const MAXIMUM_MAPPING_QUALITY_NAME: &str = "maximum-mapping-quality";
pub(crate) const FILTER_TOO_SHORT_NAME: &str = "filter-too-short";
pub(crate) const DONT_REQUIRE_SOFT_CLIPS_BOTH_ENDS_NAME: &str = "dont-require-soft-clips-both-ends";
pub(crate) const MAXIMUM_END_CLIPPED_BASES: &str = "max-clipped-bases";
pub(crate) const PL_FILTER_NAME_LONG_NAME: &str = "platform-filter-name";
pub(crate) const BLACK_LISTED_LANES_LONG_NAME: &str = "black-listed-lanes";
pub(crate) const READ_GROUP_BLACK_LIST_LONG_NAME: &str = "read-group-black-list";
pub(crate) const KEEP_READ_GROUP_LONG_NAME: &str = "keep-read-group";
pub(crate) const MAX_READ_LENGTH_ARG_NAME: &str = "max-read-length";
pub(crate) const MIN_READ_LENGTH_ARG_NAME: &str = "min-read-length";
pub(crate) const READ_NAME_LONG_NAME: &str = "read-name";
pub(crate) const KEEP_REVERSE_STRAND_ONLY_NAME: &str = "keep-reverse-strand-only";
pub(crate) const SAMPLE_NAME: &str = "sample";
pub(crate) const KEEP_INTERVAL_NAME: &str = "keep-intervals";
pub(crate) const SOFT_CLIPPED_RATIO_THRESHOLD: &str = "max-soft-clipped-ratio";
pub(crate) const SOFT_CLIPPED_LEADING_TRAILING_RATIO_THRESHOLD: &str = "max-soft-clipped-leading-trailing-ratio";
pub(crate) const READ_FILTER_TAG: &str = "read-filter-tag";
pub(crate) const READ_FILTER_TAG_COMP: &str = "read-filter-tag-comp";
pub(crate) const READ_FILTER_TAG_OP: &str = "read-filter-tag-op";
pub(crate) const READ_FILTER_EXPRESSION_LONG_NAME: &str = "read-filter-expression";
pub(crate) const MATE_TOO_DISTANT_LENGTH: &str = "mate-too-distant-length";
