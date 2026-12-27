//! Parsed fields shared by all GTF feature types. The source line is
//! retained only when needed for attribute serialization or diagnostics.
use crate::simple_interval::SimpleInterval;
use std::collections::BTreeMap;
pub(crate) struct GencodeGtfFeatureBaseData {
    pub pos: SimpleInterval,
    pub kind: String,
    pub reverse: bool,
    pub source: String,
    pub attrs: BTreeMap<String, String>,
    // Multiple tag fields are legal. A later tag must not hide "basic".
    pub hasBasicTag: bool,
    pub line: String,
    pub order: usize,
}
