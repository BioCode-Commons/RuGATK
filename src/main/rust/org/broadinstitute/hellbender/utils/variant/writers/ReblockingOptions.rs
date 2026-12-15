//! Options for handling low quality and incomplete reference blocks.
#![allow(non_snake_case)]
#[derive(Clone, Copy, Debug, Default)]
pub struct ReblockingOptions {
    dropLowQuals: bool,
    allowMissingHomRefData: bool,
    rgqThreshold: f64,
}
impl ReblockingOptions {
    pub fn new(dropLowQuals: bool, allowMissingHomRefData: bool, rgqThreshold: f64) -> Self {
        Self {
            dropLowQuals,
            allowMissingHomRefData,
            rgqThreshold,
        }
    }
    pub fn getDropLowQualsOpt(&self) -> bool {
        self.dropLowQuals
    }
    pub fn getAllowMissingHomRefDataOpt(&self) -> bool {
        self.allowMissingHomRefData
    }
    pub fn getRgqThresholdOpt(&self) -> f64 {
        self.rgqThreshold
    }
}
