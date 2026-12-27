//! The locatable view of a table row, with the location columns projected
//! out once by the codec. The remaining fields borrow the current line.
use crate::simple_interval::SimpleInterval;

pub(crate) struct XsvTableFeature<'line> {
    location: SimpleInterval,
    values: Vec<&'line str>,
}

impl<'line> XsvTableFeature<'line> {
    pub(crate) fn new(location: SimpleInterval, values: Vec<&'line str>) -> Self {
        Self { location, values }
    }
    pub(crate) fn getContig(&self) -> &str {
        self.location.getContig()
    }
    pub(crate) fn getStart(&self) -> i32 {
        self.location.getStart()
    }
    pub(crate) fn getEnd(&self) -> i32 {
        self.location.getEnd()
    }
    pub(crate) fn getValuesWithoutLocationColumns(&self) -> &[&'line str] {
        &self.values
    }
}
