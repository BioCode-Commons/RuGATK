//! Per-sample part of StandardCallerArgumentCollection. Entries override
//! the default fraction even when the stored value is zero.
#![allow(non_snake_case)]
use crate::{failure::HtsResult, variant_walker_base_native::internal};
use rupicard_jdk::java::util::hash_map::HashMap;

pub struct SampleContamination {
    defaultFraction: f64,
    sampleContamination: HashMap<String, f64>,
    mapHasContaminationSet: bool,
}
impl SampleContamination {
    pub fn new(defaultFraction: f64) -> Self {
        Self {
            defaultFraction,
            sampleContamination: HashMap::new(),
            mapHasContaminationSet: false,
        }
    }
    pub fn isSampleContaminationPresent(&self) -> bool {
        self.defaultFraction > 0.0 || self.mapHasContaminationSet
    }
    pub fn containsKey(&self, sample: &str) -> HtsResult<bool> {
        self.sampleContamination
            .containsKey(sample)
            .map_err(internal)
    }
    pub fn getSampleContamination(&self, sample: &str) -> HtsResult<f64> {
        Ok(self
            .sampleContamination
            .get(sample)
            .map_err(internal)?
            .copied()
            .unwrap_or(self.defaultFraction))
    }
    /// The loader hands over ownership; subsequent changes to its map are
    /// impossible. Use the caller's default, independent of included rows.
    pub fn setSampleContamination(&mut self, entries: HashMap<String, f64>) -> HtsResult<()> {
        self.mapHasContaminationSet = entries.values().map_err(internal)?.any(|&v| v > 0.0);
        self.sampleContamination = entries;
        Ok(())
    }
}
