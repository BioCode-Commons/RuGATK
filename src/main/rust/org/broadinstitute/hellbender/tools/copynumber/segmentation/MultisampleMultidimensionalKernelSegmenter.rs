//! Copy-number kernel segmentation across aligned samples and data types.
#![allow(non_snake_case)]
use crate::{
    allelic_count_collection::AllelicCountCollection,
    copy_number_argument_validation_utils::illegalArgument,
    copy_ratio_collection::CopyRatioCollection, failure::HtsResult, kernel_segmenter,
    param_utils,
    simple_interval::SimpleInterval, simple_interval_collection::SimpleIntervalCollection,
    simple_locatable_metadata::SimpleLocatableMetadata,
};
use commons_math::distribution::NormalDensity35;
use std::collections::HashMap;

const MIN_NUM_POINTS_REQUIRED_PER_CHROMOSOME: usize = 10;
const BALANCED_ALLELE_FRACTION: f64 = 0.5;

#[derive(Clone, Copy)]
enum Mode {
    CopyRatioOnly,
    AlleleFractionOnly,
    CopyRatioAndAlleleFraction,
}

struct MultidimensionalPoint {
    start: i32,
    end: i32,
    sampleOffset: usize,
}

impl MultidimensionalPoint {
    fn row<'a>(&self, values: &'a [f64], count: usize) -> &'a [f64] {
        &values[self.sampleOffset..self.sampleOffset + count]
    }
}

struct Chromosome {
    contig: String,
    points: Vec<MultidimensionalPoint>,
}

pub struct MultisampleMultidimensionalKernelSegmenter {
    mode: Mode,
    numSamples: usize,
    metadata: SimpleLocatableMetadata,
    multidimensionalPointsPerChromosome: Vec<Chromosome>,
    // One row per point, in the original sample order. An unused channel
    // stays empty. Row offsets continue across chromosome boundaries.
    log2CopyRatios: Vec<f64>,
    alternateAlleleFractions: Vec<f64>,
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
        // Both collections validate dictionary order and disjoint intervals.
        // Key by the exact contig name as in OverlapDetector, even when the
        // two metadata dictionaries accept equivalent sequence names.
        let sites = firstAF.getRecords();
        let mut siteRanges = HashMap::new();
        if matches!(mode, Mode::CopyRatioAndAlleleFraction) {
            let mut start = 0;
            for group in sites.chunk_by(|a, b| a.getContig() == b.getContig()) {
                let end = start + group.len();
                siteRanges.insert(group[0].getContig(), start..end);
                start = end;
            }
        }
        let mut candidates = 0..0;
        let mut chromosomes: Vec<Chromosome> = Vec::new();
        let points = if matches!(mode, Mode::AlleleFractionOnly) {
            firstAF.size()
        } else {
            firstCR.size()
        };
        let numSamples = denoisedCopyRatiosPerSample.len();
        let mut ratios = Vec::with_capacity(firstCR.size() * numSamples);
        let mut fractions = if matches!(mode, Mode::CopyRatioOnly) {
            Vec::new()
        } else {
            Vec::with_capacity(points * numSamples)
        };
        for i in 0..points {
            let interval = if matches!(mode, Mode::AlleleFractionOnly) {
                sites[i].getInterval()
            } else {
                ratios.extend(denoisedCopyRatiosPerSample.iter().map(|sample| {
                    sample.getRecords()[i].getLog2CopyRatioValue()
                }));
                firstCR.getRecords()[i].getInterval()
            };
            if chromosomes
                .last()
                .is_none_or(|c| c.contig != interval.getContig())
            {
                if matches!(mode, Mode::CopyRatioAndAlleleFraction) {
                    candidates = siteRanges.remove(interval.getContig()).unwrap_or(0..0);
                }
                chromosomes.push(Chromosome {
                    contig: interval.getContig().to_owned(),
                    points: Vec::new(),
                });
            }
            if !matches!(mode, Mode::CopyRatioOnly) {
                let site = if matches!(mode, Mode::AlleleFractionOnly) {
                    Some(i)
                } else {
                    // The first unexpired site is the comparator minimum if
                    // it overlaps. Keep it for the next interval: an allelic
                    // record can span a boundary. Coordinates are inclusive.
                    while candidates.start < candidates.end
                        && sites[candidates.start].getEnd() < interval.getStart()
                    {
                        candidates.start += 1;
                    }
                    (candidates.start < candidates.end
                        && sites[candidates.start].getStart() <= interval.getEnd())
                        .then_some(candidates.start)
                };
                fractions.extend(allelicCountsPerSample.iter().map(|sample| {
                    site.map_or(BALANCED_ALLELE_FRACTION, |j| {
                        sample.getRecords()[j].getAlternateAlleleFraction()
                    })
                }));
            }
            chromosomes.last_mut().unwrap().points.push(MultidimensionalPoint {
                start: interval.getStart(),
                end: interval.getEnd(),
                sampleOffset: i * numSamples,
            });
        }
        Ok(Self {
            mode,
            numSamples,
            log2CopyRatios: ratios,
            alternateAlleleFractions: fractions,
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
        param_utils::isPositive(maxNumSegmentsPerChromosome, "Maximum number of segments must be positive.")?;
        param_utils::isPositiveOrZero(
            kernelVarianceCopyRatio,
            "Variance of copy-ratio Gaussian kernel must be non-negative (if zero, a linear kernel will be used).",
        )?;
        param_utils::isPositiveOrZero(
            kernelVarianceAlleleFraction,
            "Variance of allele-fraction Gaussian kernel must be non-negative (if zero, a linear kernel will be used).",
        )?;
        param_utils::isPositiveOrZero(
            kernelScalingAlleleFraction,
            "Scaling of allele-fraction Gaussian kernel must be non-negative.",
        )?;
        param_utils::isPositive(kernelApproximationDimension, "Dimension of kernel approximation must be positive.")?;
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
        param_utils::isPositiveOrZero(
            numChangepointsPenaltyLinearFactor,
            "Linear factor for the penalty on the number of changepoints per chromosome must be non-negative.",
        )?;
        param_utils::isPositiveOrZero(
            numChangepointsPenaltyLogLinearFactor,
            "Log-linear factor for the penalty on the number of changepoints per chromosome must be non-negative.",
        )?;

        let kernel = self.constructKernel(
            kernelVarianceCopyRatio,
            kernelVarianceAlleleFraction,
            kernelScalingAlleleFraction,
        )?;
        let windows: Vec<_> = windowSizes.iter().map(|&n| n as usize).collect();
        let max = (maxNumSegmentsPerChromosome - 1) as usize;
        let mut segments = Vec::new();
        for chromosome in &self.multidimensionalPointsPerChromosome {
            let points = &chromosome.points;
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
                segments.push(
                    SimpleInterval::new(
                        Some(&chromosome.contig),
                        points[first].start,
                        points[end].end,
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
                let n = self.numSamples;
                match self.mode {
                    Mode::CopyRatioOnly => {
                        let a = x.row(&self.log2CopyRatios, n);
                        let b = y.row(&self.log2CopyRatios, n);
                        for i in 0..n {
                            sum += cr(a[i], b[i]);
                        }
                    }
                    Mode::AlleleFractionOnly => {
                        let a = x.row(&self.alternateAlleleFractions, n);
                        let b = y.row(&self.alternateAlleleFractions, n);
                        for i in 0..n {
                            sum += af(a[i], b[i]);
                        }
                    }
                    Mode::CopyRatioAndAlleleFraction => {
                        let a = x.row(&self.log2CopyRatios, n);
                        let b = y.row(&self.log2CopyRatios, n);
                        let c = x.row(&self.alternateAlleleFractions, n);
                        let d = y.row(&self.alternateAlleleFractions, n);
                        for i in 0..n {
                            sum += cr(a[i], b[i]) + scaling * af(c[i], d[i]);
                        }
                    }
                }
                sum
            },
        )
    }
}
