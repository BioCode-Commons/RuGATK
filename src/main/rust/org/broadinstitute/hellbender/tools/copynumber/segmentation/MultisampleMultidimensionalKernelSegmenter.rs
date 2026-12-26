//! Copy-number kernel segmentation across aligned samples and data types.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio_collection::CopyRatioCollection, failure::HtsResult, kernel_segmenter,
    simple_interval::SimpleInterval, simple_interval_collection::SimpleIntervalCollection,
    simple_locatable_metadata::SimpleLocatableMetadata,
};
use commons_math::distribution::NormalDensity35;

const MIN_NUM_POINTS_REQUIRED_PER_CHROMOSOME: usize = 10;
const BALANCED_ALLELE_FRACTION: f64 = 0.5;

#[derive(Clone, Copy)]
enum Mode {
    CopyRatioOnly,
    AlleleFractionOnly,
    CopyRatioAndAlleleFraction,
}

struct MultidimensionalPoint {
    interval: SimpleInterval,
    log2CopyRatios: Vec<f64>,
    alternateAlleleFractions: Vec<f64>,
}

pub struct MultisampleMultidimensionalKernelSegmenter {
    mode: Mode,
    numSamples: usize,
    metadata: SimpleLocatableMetadata,
    multidimensionalPointsPerChromosome: Vec<Vec<MultidimensionalPoint>>,
}

impl MultisampleMultidimensionalKernelSegmenter {
    pub fn new(
        denoisedCopyRatiosPerSample: &[CopyRatioCollection],
        allelicCountsPerSample: &[AllelicCountCollection],
    ) -> HtsResult<Self> {
        Self::validateInputs(denoisedCopyRatiosPerSample, allelicCountsPerSample)?;
        let firstCR = &denoisedCopyRatiosPerSample[0];
        let firstAF = &allelicCountsPerSample[0];
        let mode = if firstAF.size() == 0 {
            Mode::CopyRatioOnly
        } else if firstCR.size() == 0 {
            Mode::AlleleFractionOnly
        } else {
            Mode::CopyRatioAndAlleleFraction
        };
        let detector = matches!(mode, Mode::CopyRatioAndAlleleFraction)
            .then(|| firstAF.getOverlapDetector())
            .transpose()?;
        let mut chromosomes: Vec<Vec<MultidimensionalPoint>> = Vec::new();
        let points = if matches!(mode, Mode::AlleleFractionOnly) {
            firstAF.size()
        } else {
            firstCR.size()
        };
        for i in 0..points {
            let mut ratios = Vec::new();
            let mut fractions = Vec::new();
            let (interval, site) = match mode {
                Mode::AlleleFractionOnly => (firstAF.getRecords()[i].getInterval(), Some(i)),
                Mode::CopyRatioOnly | Mode::CopyRatioAndAlleleFraction => {
                    let cr = &firstCR.getRecords()[i];
                    ratios = denoisedCopyRatiosPerSample
                        .iter()
                        .map(|sample| sample.getRecords()[i].getLog2CopyRatioValue())
                        .collect();
                    // Site indices are strictly dictionary-sorted. Taking the
                    // smallest index chooses the same overlap as the comparator.
                    let site = detector
                        .as_ref()
                        .and_then(|d| d.getOverlaps(cr).into_iter().min());
                    (cr.getInterval(), site)
                }
            };
            if !matches!(mode, Mode::CopyRatioOnly) {
                fractions = allelicCountsPerSample
                    .iter()
                    .map(|sample| {
                        site.map_or(BALANCED_ALLELE_FRACTION, |j| {
                            sample.getRecords()[j].getAlternateAlleleFraction()
                        })
                    })
                    .collect();
            }
            if chromosomes
                .last()
                .and_then(|c| c.first())
                .is_none_or(|point| point.interval.getContig() != interval.getContig())
            {
                chromosomes.push(Vec::new());
            }
            chromosomes.last_mut().unwrap().push(MultidimensionalPoint {
                interval: interval.clone(),
                log2CopyRatios: ratios,
                alternateAlleleFractions: fractions,
            });
        }
        Ok(Self {
            mode,
            numSamples: denoisedCopyRatiosPerSample.len(),
            metadata: SimpleLocatableMetadata::fromMetadata(firstCR.getMetadata()),
            multidimensionalPointsPerChromosome: chromosomes,
        })
    }

    fn validateInputs(
        copies: &[CopyRatioCollection],
        counts: &[AllelicCountCollection],
    ) -> HtsResult<()> {
        if copies.is_empty() || counts.is_empty() {
            return Err(illegalArgument(
                "The collection is empty: collection must not be null or empty.",
            ));
        }
        if copies.len() != counts.len() {
            return Err(illegalArgument(
                "Number of copy-ratio and allelic-count collections must be equal.",
            ));
        }
        if copies
            .iter()
            .zip(counts)
            .any(|(cr, af)| cr.getMetadata() != af.getMetadata())
        {
            return Err(illegalArgument("Metadata do not match across copy-ratio and allelic-count collections for the samples.  Check that the sample orders for the corresponding inputs are identical."));
        }
        for cr in &copies[1..] {
            if !cr
                .getRecords()
                .iter()
                .map(|r| r.getInterval())
                .eq(copies[0].getRecords().iter().map(|r| r.getInterval()))
            {
                return Err(illegalArgument(
                    "Copy-ratio intervals must be identical across all samples.",
                ));
            }
        }
        for af in &counts[1..] {
            if !af
                .getRecords()
                .iter()
                .map(|r| r.getInterval())
                .eq(counts[0].getRecords().iter().map(|r| r.getInterval()))
            {
                return Err(illegalArgument(
                    "Allelic-count sites must be identical across all samples.",
                ));
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub fn findSegmentation(
        &self,
        maxNumSegmentsPerChromosome: i32,
        kernelVarianceCopyRatio: f64,
        kernelVarianceAlleleFraction: f64,
        kernelScalingAlleleFraction: f64,
        kernelApproximationDimension: i32,
        windowSizes: &[i32],
        numChangepointsPenaltyLinearFactor: f64,
        numChangepointsPenaltyLogLinearFactor: f64,
    ) -> HtsResult<SimpleIntervalCollection> {
        if maxNumSegmentsPerChromosome <= 0 {
            return Err(illegalArgument(
                "Maximum number of segments must be positive.",
            ));
        }
        if !(kernelVarianceCopyRatio >= 0.) {
            return Err(illegalArgument("Variance of copy-ratio Gaussian kernel must be non-negative (if zero, a linear kernel will be used)."));
        }
        if !(kernelVarianceAlleleFraction >= 0.) {
            return Err(illegalArgument("Variance of allele-fraction Gaussian kernel must be non-negative (if zero, a linear kernel will be used)."));
        }
        if !(kernelScalingAlleleFraction >= 0.) {
            return Err(illegalArgument(
                "Scaling of allele-fraction Gaussian kernel must be non-negative.",
            ));
        }
        if kernelApproximationDimension <= 0 {
            return Err(illegalArgument(
                "Dimension of kernel approximation must be positive.",
            ));
        }
        if windowSizes.iter().any(|&v| v <= 0) {
            return Err(illegalArgument("Window sizes must all be positive."));
        }
        if windowSizes
            .iter()
            .enumerate()
            .any(|(i, x)| windowSizes[..i].contains(x))
        {
            return Err(illegalArgument("Window sizes must all be unique."));
        }
        if !(numChangepointsPenaltyLinearFactor >= 0.) {
            return Err(illegalArgument("Linear factor for the penalty on the number of changepoints per chromosome must be non-negative."));
        }
        if !(numChangepointsPenaltyLogLinearFactor >= 0.) {
            return Err(illegalArgument("Log-linear factor for the penalty on the number of changepoints per chromosome must be non-negative."));
        }

        let kernel = self.constructKernel(
            kernelVarianceCopyRatio,
            kernelVarianceAlleleFraction,
            kernelScalingAlleleFraction,
        )?;
        let windows: Vec<_> = windowSizes.iter().map(|&n| n as usize).collect();
        let max = (maxNumSegmentsPerChromosome - 1) as usize;
        let mut segments = Vec::new();
        for points in &self.multidimensionalPointsPerChromosome {
            let mut changes = if points.len() < MIN_NUM_POINTS_REQUIRED_PER_CHROMOSOME {
                Vec::new()
            } else {
                kernel_segmenter::findChangepoints(
                    points,
                    max,
                    &kernel,
                    kernelApproximationDimension as usize,
                    &windows,
                    numChangepointsPenaltyLinearFactor,
                    numChangepointsPenaltyLogLinearFactor,
                    true,
                )?
            };
            changes.push(points.len() - 1);
            let mut first = 0;
            for end in changes {
                let start = &points[first].interval;
                segments.push(
                    SimpleInterval::new(
                        Some(start.getContig()),
                        start.getStart(),
                        points[end].interval.getEnd(),
                    )
                    .map_err(illegalArgument)?,
                );
                first = end + 1;
            }
        }
        SimpleIntervalCollection::new(&self.metadata, segments)
    }

    fn constructKernel(
        &self,
        copyVariance: f64,
        alleleVariance: f64,
        scaling: f64,
    ) -> HtsResult<impl Fn(&MultidimensionalPoint, &MultidimensionalPoint) -> f64 + '_> {
        let kernel = |variance: f64| {
            let sd = variance.sqrt();
            let gaussian = (sd != 0.)
                .then(|| NormalDensity35::new(sd))
                .transpose()
                .map_err(illegalArgument)?;
            Ok::<_, crate::failure::Failure>(move |x, y| {
                gaussian.map_or_else(|| x * y, |g| g.density(x, y))
            })
        };
        let cr = kernel(copyVariance)?;
        let af = kernel(alleleVariance)?;
        Ok(
            move |x: &MultidimensionalPoint, y: &MultidimensionalPoint| {
                let mut sum = 0.;
                for i in 0..self.numSamples {
                    sum += match self.mode {
                        Mode::CopyRatioOnly => cr(x.log2CopyRatios[i], y.log2CopyRatios[i]),
                        Mode::AlleleFractionOnly => {
                            af(x.alternateAlleleFractions[i], y.alternateAlleleFractions[i])
                        }
                        Mode::CopyRatioAndAlleleFraction => {
                            cr(x.log2CopyRatios[i], y.log2CopyRatios[i])
                                + scaling
                                    * af(
                                        x.alternateAlleleFractions[i],
                                        y.alternateAlleleFractions[i],
                                    )
                        }
                    };
                }
                sum
            },
        )
    }
}
