#![allow(non_snake_case)]
use crate::{
    failure::{Failure, HtsResult},
    hdf5_file::{HDF5File, Writer},
    variant_annotations_model::absolute,
};
use std::path::Path;
pub const SCORES_PATH: &str = "/data/scores";
pub trait VariantAnnotationsScorer {
    fn score(&self, inputAnnotationsFile: &Path, outputScoresFile: &Path) -> HtsResult<()>;
}
pub fn readScores(inputFile: &Path) -> HtsResult<Vec<f64>> {
    let path = absolute(inputFile)?;
    HDF5File::open(&path).and_then(|f|f.readDoubleArray(SCORES_PATH))
 .map_err(|e|Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Exception encountered during reading of scores from {}: {e}",path.display())))
}
pub fn writeScores(outputFile: &Path, scores: &[f64]) -> HtsResult<()> {
    let path = absolute(outputFile)?;
    let mut f = Writer::new();
    f.makeDoubleArray(SCORES_PATH,scores).and_then(|()|f.close(&path))
 .map_err(|e|Failure(3,format!("org.broadinstitute.hellbender.exceptions.GATKException: Exception encountered during writing of scores to {}: {e}",path.display())))
}

/// The 4.7 scorer uses Hipparchus 2.0. The Commons Math distribution
/// calculates a different CDF even on ordinary finite calibration data.
#[cfg(feature = "jvm-free")]
pub(crate) fn createScoreToCalibrationSensitivityConverter(
    calibrationScores: &[f64],
) -> HtsResult<rupicard_hipparchus::EmpiricalDistribution> {
    if !calibrationScores.iter().all(|x| x.is_finite()) {
        return Err(crate::queryname_sam::exception(
            "java.lang.IllegalArgumentException",
            "Calibration scores must all be finite.",
        ));
    }
    rupicard_hipparchus::EmpiricalDistribution::load(calibrationScores)
        .map_err(crate::variant_walker_base_native::internal)
}
