//! Single-sample standardization and denoising against a read-count panel.
#![allow(non_snake_case)]
use crate::{
    copy_number_argument_validation_utils::illegalArgument,
    failure::{Failure, HtsResult},
    gc_bias_corrector::GCBiasCorrector,
    matrix_summary_utils::getRowMedians,
};
#[cfg(not(target_arch = "x86_64"))]
use commons_math::special::natural_log;
#[cfg(target_arch = "x86_64")]
#[inline]
fn natural_log(value: f64) -> f64 {
    rupicard_jdk::java::lang::math::log_with_reciprocal(
        value,
        crate::math_utils_native::reciprocalEstimate,
    )
}
use crate::matrix_summary_utils::{getColumnMedians, median};
use crate::{
    locatable_metadata::LocatableMetadata, simple_count_collection::SimpleCountCollection,
    simple_sample_locatable_metadata::SimpleSampleLocatableMetadata,
    svd_denoised_copy_ratio_result::SVDDenoisedCopyRatioResult,
    svd_read_count_panel_of_normals::SVDReadCountPanelOfNormals,
};
use commons_math::inference::Percentile;
use std::collections::HashSet;

const EPSILON: f64 = 1e-9;

pub struct PreprocessedStandardizedResult {
    pub preprocessedStandardizedValues: Vec<Vec<f64>>,
    pub panelIntervalFractionalMedians: Vec<f64>,
    pub filterSamples: Vec<bool>,
    pub filterIntervals: Vec<bool>,
}

pub struct PanelPreprocessing {
    pub minimumIntervalMedianPercentile: f64,
    pub maximumZerosInSamplePercentage: f64,
    pub maximumZerosInIntervalPercentage: f64,
    pub extremeSampleMedianPercentile: f64,
    pub doImputeZeros: bool,
    pub extremeOutlierTruncationPercentile: f64,
}

fn percentiles(mut values: Vec<f64>, p: f64) -> HtsResult<(f64, f64)> {
    values.retain(|v| !v.is_nan());
    values.sort_unstable_by(f64::total_cmp);
    let percentile = |q| {
        Percentile::new(q)
            .map(|x| x.evaluate_sorted(&values))
            .map_err(illegalArgument)
    };
    Ok((percentile(p)?, percentile(100. - p)?))
}

pub fn preprocessAndStandardizePanel(
    readCounts: &mut [Vec<f64>],
    intervalGCContent: Option<&[f64]>,
    params: &PanelPreprocessing,
) -> HtsResult<PreprocessedStandardizedResult> {
    let mut result = preprocessPanel(readCounts, intervalGCContent, params)?;
    let rows = &mut result.preprocessedStandardizedValues;
    let medians = getRowMedians(&rows.iter().map(Vec::as_slice).collect::<Vec<_>>());
    for (index, &value) in medians.iter().enumerate() {
        if !(value > 0.) {
            return Err(illegalArgument(if rows.len() == 1 {
                "Sample does not have a positive sample median.".to_owned()
            } else {
                format!("Sample at index {index} does not have a positive sample median.")
            }));
        }
    }
    let invLog2 = 1. / natural_log(2.);
    for (row, m) in rows.iter_mut().zip(medians) {
        for value in row {
            *value = safeLog2(*value / m, invLog2);
        }
    }
    let logMedians = getRowMedians(&rows.iter().map(Vec::as_slice).collect::<Vec<_>>());
    let medianOfSampleMedians = median(&logMedians);
    for value in rows.iter_mut().flatten() {
        *value -= medianOfSampleMedians;
    }
    Ok(result)
}

fn countNumberPassingFilter(filter: &[bool]) -> HtsResult<usize> {
    let count = filter.iter().filter(|&&skip| !skip).count();
    if count == 0 {
        return Err(crate::variant_walker::native::user(
            "Bad input: Filtering removed all samples or intervals.  Select less strict filtering criteria."));
    }
    Ok(count)
}

fn preprocessPanel(
    readCounts: &mut [Vec<f64>],
    intervalGCContent: Option<&[f64]>,
    params: &PanelPreprocessing,
) -> HtsResult<PreprocessedStandardizedResult> {
    let numOriginalSamples = readCounts.len();
    let numOriginalIntervals = readCounts
        .first()
        .ok_or_else(|| illegalArgument("Empty matrix."))?
        .len();
    if numOriginalIntervals == 0
        || readCounts
            .iter()
            .any(|row| row.len() != numOriginalIntervals)
    {
        return Err(illegalArgument("Invalid read-count matrix dimensions."));
    }
    for row in readCounts.iter_mut() {
        transformToFractionalCoverage(row);
        performOptionalGCBiasCorrection(row, intervalGCContent)?;
    }
    let mut filterSamples = vec![false; numOriginalSamples];
    let mut filterIntervals = vec![false; numOriginalIntervals];
    let originalIntervalMedians =
        getColumnMedians(&readCounts.iter().map(Vec::as_slice).collect::<Vec<_>>());
    if params.minimumIntervalMedianPercentile != 0. {
        let mut work = originalIntervalMedians.clone();
        work.retain(|v| !v.is_nan());
        work.sort_unstable_by(f64::total_cmp);
        let threshold = Percentile::new(params.minimumIntervalMedianPercentile)
            .map_err(illegalArgument)?
            .evaluate_sorted(&work);
        for (skip, &value) in filterIntervals.iter_mut().zip(&originalIntervalMedians) {
            *skip = value <= threshold;
        }
        countNumberPassingFilter(&filterIntervals)?;
    }
    for row in readCounts.iter_mut() {
        for (i, value) in row.iter_mut().enumerate() {
            if !filterIntervals[i] {
                *value /= originalIntervalMedians[i];
            }
        }
    }
    if params.maximumZerosInSamplePercentage != 100. {
        let n = countNumberPassingFilter(&filterIntervals)? as f64;
        for (row, skip) in readCounts.iter().zip(&mut filterSamples) {
            let zeros = row
                .iter()
                .zip(&filterIntervals)
                .filter(|(value, reject)| !**reject && **value == 0.)
                .count();
            *skip = (zeros as f64) / n >= params.maximumZerosInSamplePercentage / 100.;
        }
        countNumberPassingFilter(&filterSamples)?;
    }
    if params.maximumZerosInIntervalPercentage != 100. {
        let n = countNumberPassingFilter(&filterSamples)? as f64;
        for (i, skip) in filterIntervals.iter_mut().enumerate() {
            if *skip {
                continue;
            }
            let zeros = readCounts
                .iter()
                .zip(&filterSamples)
                .filter(|(row, reject)| !**reject && row[i] == 0.)
                .count();
            *skip = (zeros as f64) / n >= params.maximumZerosInIntervalPercentage / 100.;
        }
        countNumberPassingFilter(&filterIntervals)?;
    }
    let select = |row: &[f64]| -> Vec<f64> {
        row.iter()
            .zip(&filterIntervals)
            .filter_map(|(&v, &skip)| (!skip).then_some(v))
            .collect()
    };
    if params.extremeSampleMedianPercentile != 0. {
        // As in GATK, sample thresholds include samples already filtered.
        let medians = readCounts
            .iter()
            .map(|row| median(&select(row)))
            .collect::<Vec<_>>();
        let (low, high) = percentiles(medians.clone(), params.extremeSampleMedianPercentile)?;
        for (value, skip) in medians.into_iter().zip(&mut filterSamples) {
            *skip |= value < low || value > high;
        }
        countNumberPassingFilter(&filterSamples)?;
    }
    let mut values = readCounts
        .iter()
        .zip(&filterSamples)
        .filter_map(|(row, &skip)| (!skip).then(|| select(row)))
        .collect::<Vec<_>>();
    let panelIntervalFractionalMedians = select(&originalIntervalMedians);
    if params.doImputeZeros {
        for i in 0..panelIntervalFractionalMedians.len() {
            if !values.iter().any(|row| row[i] == 0.) {
                continue;
            }
            let positive = values
                .iter()
                .map(|row| row[i])
                .filter(|&v| v > 0.)
                .collect::<Vec<_>>();
            let replacement = median(&positive);
            for row in &mut values {
                if row[i] == 0. {
                    row[i] = replacement;
                }
            }
        }
    }
    if params.extremeOutlierTruncationPercentile != 0.
        && values
            .len()
            .saturating_mul(panelIntervalFractionalMedians.len())
            <= i32::MAX as usize
    {
        let (low, high) = percentiles(values.concat(), params.extremeOutlierTruncationPercentile)?;
        for value in values.iter_mut().flatten() {
            if *value < low {
                *value = low;
            } else if *value > high {
                *value = high;
            }
        }
    }
    Ok(PreprocessedStandardizedResult {
        preprocessedStandardizedValues: values,
        panelIntervalFractionalMedians,
        filterSamples,
        filterIntervals,
    })
}

pub fn denoise<P: SVDReadCountPanelOfNormals + ?Sized>(
    panel: &P,
    readCounts: &SimpleCountCollection,
    numEigensamples: usize,
) -> HtsResult<SVDDenoisedCopyRatioResult> {
    let _dictionary = panel.getSequenceDictionary()?;
    if numEigensamples > panel.getNumEigensamples()? {
        return Err(illegalArgument("Number of eigensamples to use for denoising is greater than the number available in the panel of normals."));
    }
    if !panel
        .getOriginalIntervals()?
        .iter()
        .eq(readCounts.getIntervals())
    {
        return Err(illegalArgument("Sample intervals must be identical to the original intervals used to build the panel of normals."));
    }
    let values = readCounts
        .getRecords()
        .iter()
        .map(|r| f64::from(r.getCount()))
        .collect();
    let standardized = preprocessAndStandardizeSampleWithPanel(panel, values)?;
    let denoised = if numEigensamples == 0 {
        None
    } else {
        Some(subtractProjection(
            &standardized,
            &panel.getEigensampleVectors()?,
            numEigensamples,
        )?)
    };
    let metadata = SimpleSampleLocatableMetadata::fromParts(
        readCounts.getSampleMetadata().clone(),
        readCounts.getMetadata().getSequenceDictionary().clone(),
    );
    let intervals = panel.getPanelIntervals()?.iter().collect::<Vec<_>>();
    SVDDenoisedCopyRatioResult::new(
        metadata,
        &intervals,
        &standardized,
        denoised.as_deref().unwrap_or(&standardized),
    )
}

pub fn preprocessAndStandardizeSample(
    readCounts: &[f64],
    intervalGCContent: Option<&[f64]>,
) -> HtsResult<Vec<f64>> {
    if intervalGCContent.is_some_and(|gc| gc.len() != readCounts.len()) {
        return Err(illegalArgument(
            "Number of intervals for read counts must match those for GC-content annotations.",
        ));
    }
    if readCounts.is_empty() {
        return Err(Failure(3,"org.apache.commons.math3.exception.NoDataException: matrix must have at least one column".into()));
    }
    let mut result = readCounts.to_vec();
    transformToFractionalCoverage(&mut result);
    performOptionalGCBiasCorrection(&mut result, intervalGCContent)?;
    standardize(result)
}

fn preprocessAndStandardizeSampleWithPanel<P: SVDReadCountPanelOfNormals + ?Sized>(
    panel: &P,
    mut readCounts: Vec<f64>,
) -> HtsResult<Vec<f64>> {
    transformToFractionalCoverage(&mut readCounts);
    performOptionalGCBiasCorrection(
        &mut readCounts,
        panel.getOriginalIntervalGCContent()?.as_deref(),
    )?;
    // Select in the original coordinate order after applying the full GC curve.
    let panelIntervals: HashSet<_> = panel.getPanelIntervals()?.iter().collect();
    let mut result = panel
        .getOriginalIntervals()?
        .iter()
        .zip(readCounts)
        .filter_map(|(region, value)| panelIntervals.contains(region).then_some(value))
        .collect::<Vec<_>>();
    let medians = panel.getPanelIntervalFractionalMedians()?;
    if result.len() != medians.len() {
        return Err(illegalArgument(
            "Number of panel intervals and fractional medians must match.",
        ));
    }
    for (value, median) in result.iter_mut().zip(medians) {
        *value /= median;
    }
    standardize(result)
}

fn standardize(mut result: Vec<f64>) -> HtsResult<Vec<f64>> {
    divideBySampleMedianAndTransformToLog2(&mut result)?;
    let sampleLog2Median = getRowMedians(&[&result])[0];
    for value in &mut result {
        *value -= sampleLog2Median;
    }
    Ok(result)
}

fn subtractProjection(
    standardizedValues: &[f64],
    eigensampleVectors: &[Vec<f64>],
    numEigensamples: usize,
) -> HtsResult<Vec<f64>> {
    if numEigensamples == 0 {
        return Ok(standardizedValues.to_vec());
    }
    if standardizedValues.len() != eigensampleVectors.len()
        || eigensampleVectors
            .iter()
            .any(|row| row.len() < numEigensamples)
    {
        return Err(illegalArgument(
            "Incompatible dimensions of standardized values and eigensample vectors.",
        ));
    }
    // Preserve the reduction order of both Array2DRowRealMatrix.multiply calls.
    let mut coefficients = vec![0.; numEigensamples];
    for (&value, row) in standardizedValues.iter().zip(eigensampleVectors) {
        for (sum, &loading) in coefficients.iter_mut().zip(row) {
            *sum += value * loading;
        }
    }
    Ok(standardizedValues
        .iter()
        .zip(eigensampleVectors)
        .map(|(&value, row)| {
            let projection = coefficients
                .iter()
                .zip(row)
                .fold(0., |sum, (x, y)| sum + x * y);
            value - projection
        })
        .collect())
}

pub fn transformToFractionalCoverage(matrix: &mut [f64]) {
    let sampleSum = matrix.iter().fold(0., |sum, x| sum + x);
    for value in matrix {
        *value /= sampleSum;
    }
}

fn performOptionalGCBiasCorrection(
    matrix: &mut [f64],
    intervalGCContent: Option<&[f64]>,
) -> HtsResult<()> {
    if let Some(gc) = intervalGCContent {
        GCBiasCorrector::correctGCBias(matrix, gc)?;
    }
    Ok(())
}

pub fn divideBySampleMedianAndTransformToLog2(matrix: &mut [f64]) -> HtsResult<()> {
    let sampleMedian = getRowMedians(&[matrix])[0];
    if !(sampleMedian > 0.) {
        return Err(illegalArgument(
            "Sample does not have a positive sample median.",
        ));
    }
    let invLog2 = 1. / natural_log(2.);
    for value in matrix {
        *value = safeLog2(*value / sampleMedian, invLog2);
    }
    Ok(())
}

fn safeLog2(x: f64, invLog2: f64) -> f64 {
    natural_log(if x < EPSILON { EPSILON } else { x }) * invLog2
}
