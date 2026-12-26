//! TrainingSet feature input tags for VariantRecalibrator.
#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    variant_walker::native::user,
};
use rupicard_barclay::argparser::tagged_argument_parser::ParsedArgument;
use rupicard_jdk::java::lang::{double, j_str::JStr};

#[derive(Default)]
pub(crate) struct TrainingSet {
    pub isKnown: bool,
    pub isTraining: bool,
    pub isAntiTraining: bool,
    pub isTruth: bool,
    pub isConsensus: bool,
    pub prior: f64,
}
impl TrainingSet {
    pub(crate) fn new(tag: Option<&str>) -> HtsResult<Self> {
        let mut result = Self::default();
        if let Some(raw) = tag {
            let parsed =
                ParsedArgument::of("resource", raw).map_err(|e| Failure(1, e.to_string()))?;
            for (key, value) in parsed.attributes {
                let yes = value == "true";
                match key.as_str() {
                    "known" => result.isKnown = yes,
                    "training" => result.isTraining = yes,
                    "bad" => result.isAntiTraining = yes,
                    "truth" => result.isTruth = yes,
                    "consensus" => result.isConsensus = yes,
                    "prior" => result.prior = double::parseDouble(&JStr::from(value.as_str()))
                        .map_err(|_| {
                            user("Unknown file is malformed: Malformed floating point valueprior")
                        })?,
                    _ => {}
                }
            }
        }
        Ok(result)
    }
}
