//! Integer distributions used for insert sizes in SV read metadata.
#![allow(non_snake_case, non_camel_case_types)]
use crate::{
    failure::{Failure, HtsResult},
    spark_int_histogram::{EmpiricalDistribution, IntHistogram},
    sv_read_metadata::{ReadMetadata, CDF_PREFIX},
};
use commons_math::{
    distribution::{LogNormalDistribution35, NormalDensity35},
    error::MathError,
    special::fast_log_35,
};
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, FormatUtil};
use rupicard_jdk::java::lang::math;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum InsertSizeDistributionShape {
    NORMAL,
    LOG_NORMAL,
    EMPIRICAL,
}

enum Distribution {
    Normal {
        normal: NormalDensity35,
        mu: f64,
        zeroCumulative: f64,
        normalization: f64,
    },
    LogNormal(LogNormalDistribution35),
    Empirical(EmpiricalDistribution),
}

/// The deterministic methods of the AbstractIntegerDistribution returned
/// by InsertSizeDistributionShape. None of these methods sample the RNG.
pub struct IntegerDistribution {
    dist: Distribution,
    mean: f64,
    variance: f64,
}

fn convergence(err: MathError) -> Failure {
    Failure(3, format!("org.apache.commons.math3.exception.ConvergenceException: {err}"))
}

impl IntegerDistribution {
    pub fn probability(&self, x: i32) -> HtsResult<f64> {
        let i = f64::from(x);
        match &self.dist {
            Distribution::Normal { normal, mu, normalization, .. } => {
                let upper = normal.cumulative_probability(*mu, i + 0.5).map_err(convergence)?;
                let lower = normal.cumulative_probability(*mu, i - 0.5).map_err(convergence)?;
                Ok(normalization * (upper - lower))
            }
            Distribution::LogNormal(real) => {
                let upper = real.cumulative_probability(i + 0.5).map_err(convergence)?;
                let lower = real.cumulative_probability(i - 0.5).map_err(convergence)?;
                Ok(upper - lower)
            }
            Distribution::Empirical(hist) => Ok(hist.probability(x)),
        }
    }
    pub fn cumulativeProbability(&self, x: i32) -> HtsResult<f64> {
        let endpoint = f64::from(x) + 0.5;
        match &self.dist {
            Distribution::Normal { normal, mu, zeroCumulative, normalization } => {
                let upper = normal.cumulative_probability(*mu, endpoint).map_err(convergence)?;
                Ok((upper - zeroCumulative) * normalization)
            }
            Distribution::LogNormal(real) => real.cumulative_probability(endpoint).map_err(convergence),
            Distribution::Empirical(hist) => Ok(hist.cumulativeProbability(x)),
        }
    }
    pub fn logProbability(&self, x: i32) -> HtsResult<f64> {
        Ok(fast_log_35(self.probability(x)?))
    }
    pub fn getNumericalMean(&self) -> f64 { self.mean }
    pub fn getNumericalVariance(&self) -> f64 { self.variance }
    pub fn getSupportLowerBound(&self) -> i32 { 0 }
    pub fn getSupportUpperBound(&self) -> i32 { i32::MAX }
    pub fn isSupportConnected(&self) -> bool { true }
}

fn log(x: f64) -> f64 {
    #[cfg(target_arch = "x86_64")]
    { math::log_with_reciprocal(x, crate::math_utils_native::reciprocalEstimate) }
    #[cfg(not(target_arch = "x86_64"))]
    { commons_math::special::natural_log(x) }
}

fn malformed(why: String) -> Failure {
    Failure(2, format!("org.broadinstitute.hellbender.exceptions.UserException$MalformedFile: Unknown file is malformed: {why}"))
}

fn missing(path: &str) -> Failure {
    malformed(format!("Could not find any insert-sizes in {path}"))
}

pub(crate) fn badInput(why: String) -> Failure {
    Failure(2, format!("org.broadinstitute.hellbender.exceptions.UserException$BadInput: Bad input: {why}"))
}

fn nonpositive(field: &str, value: f64) -> Failure {
    Failure(3, format!("org.apache.commons.math3.exception.NotStrictlyPositiveException: {field} ({value})"))
}

fn empirical(path: &str, hist: IntHistogram, modeCount: i64) -> HtsResult<IntegerDistribution> {
    if hist.getTotalObservations() == 0 {
        return Err(missing(path));
    }
    let histogram = hist.empiricalDistribution((modeCount / 1_000_000).max(1) as i32)?;
    Ok(IntegerDistribution {
        mean: histogram.mean,
        variance: histogram.variance,
        dist: Distribution::Empirical(histogram),
    })
}

impl InsertSizeDistributionShape {
    pub fn aliases(self) -> &'static [&'static str] {
        match self {
            Self::NORMAL => &["N", "Gauss", "Gaussian"],
            Self::LOG_NORMAL => &["LogNormal", "LnN"],
            Self::EMPIRICAL => &["E", "Emp"],
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::NORMAL => "NORMAL",
            Self::LOG_NORMAL => "LOG_NORMAL",
            Self::EMPIRICAL => "EMPIRICAL",
        }
    }

    pub fn decode(name: &str) -> Option<Self> {
        [Self::NORMAL, Self::LOG_NORMAL, Self::EMPIRICAL].into_iter()
            .find(|shape| shape.name().eq_ignore_ascii_case(name)
                || shape.aliases().iter().any(|alias| alias.eq_ignore_ascii_case(name)))
    }

    pub fn fromMeanAndStdDeviation(self, mean: f64, stddev: f64) -> HtsResult<IntegerDistribution> {
        match self {
            Self::NORMAL => {
                let normal = NormalDensity35::new(stddev)
                    .map_err(|_| nonpositive("standard deviation", stddev))?;
                let zeroCumulative = normal.cumulative_probability(mean, -0.5).map_err(convergence)?;
                let zeroProb = normal.density(mean, 0.);
                let normalization = 1. / (1. - zeroCumulative);
                let sigmaSquare = stddev * stddev;
                let sigma = math::sqrt(sigmaSquare);
                let newMean = mean + sigma * zeroProb * normalization;
                let weighted = zeroProb * normalization;
                let newVariance = sigmaSquare * (1. + normalization * (-mean / sigma) * zeroProb
                    - weighted * weighted);
                Ok(IntegerDistribution {
                    dist: Distribution::Normal { normal, mu: mean, zeroCumulative, normalization },
                    mean: newMean,
                    variance: newVariance,
                })
            }
            Self::LOG_NORMAL => {
                let var = stddev * stddev;
                let scale = 2. * log(mean) - 0.5 * log(var + mean * mean);
                let shape = math::sqrt(log(1. + var / (mean * mean)));
                let real = LogNormalDistribution35::new(scale, shape)
                    .map_err(|_| nonpositive("shape", shape))?;
                Ok(IntegerDistribution {
                    dist: Distribution::LogNormal(real),
                    mean: real.numerical_mean(),
                    variance: real.numerical_variance(),
                })
            }
            Self::EMPIRICAL => Err(badInput("Empirical insert-size-distribution needs a meta-file".into())),
        }
    }

    pub fn fromReadMetadataFile(self, path: &str) -> HtsResult<IntegerDistribution> {
        match self.fromSerializationFile(path) {
            Err(e) if e.0 != 69 => self.fromTextFile(path),
            result => result,
        }
    }

    pub fn fromTextFile(self, path: &str) -> HtsResult<IntegerDistribution> {
        let unreadable = || Failure(2, format!("org.broadinstitute.hellbender.exceptions.UserException$CouldNotReadInputFile: {path}"));
        let file = ReadMetadata::openMetadataInput(path)?;
        let mut reader = BufferedLineReader::new(file);
        let parse = FormatUtil::new();
        let mut hist = (self == Self::EMPIRICAL).then(|| IntHistogram::new(2000));
        let mut modeCount = 0;
        let (mut totalSum, mut totalSqSum, mut totalCount) = (0., 0., 0i64);
        while let Some(line) = reader.readLine().map_err(|_| unreadable())? {
            let Some(after) = line.strip_prefix(CDF_PREFIX) else { continue };
            // Java's substring skips exactly one UTF-16 code unit after the prefix.
            let Some(separator) = after.chars().next() else {
                return Err(Failure(3, format!("java.lang.StringIndexOutOfBoundsException: begin {}, end {}, length {}",
                    CDF_PREFIX.len() + 1, CDF_PREFIX.len(), CDF_PREFIX.len())));
            };
            let data = &after[separator.len_utf8()..];
            let cdf = data.trim_end_matches('\t');
            if !data.is_empty() && cdf.is_empty() { continue; }
            let mut leftCdf = 0i64;
            for (value, text) in cdf.split('\t').enumerate() {
                let token = (value == 0 && separator.len_utf16() == 2)
                    .then(|| format!("\u{fffd}{text}"));
                let reading = parse.parseLong(token.as_deref().unwrap_or(text)).map_err(|message| {
                    if self == Self::EMPIRICAL {
                        Failure(3, format!("java.lang.NumberFormatException: {message}"))
                    } else {
                        malformed(format!("the CDF contains non-numbers in {path}"))
                    }
                })?;
                let frequency = reading.wrapping_sub(leftCdf);
                if let Some(hist) = &mut hist {
                    // EMPIRICAL.fromTextFile in 4.7 never advances leftCdf.
                    // A cumulative value is therefore added as a count.
                    hist.addFrequency(value, frequency)?;
                    modeCount = modeCount.max(hist.getNObservations(value)?);
                } else {
                    leftCdf = reading;
                    let i = value as i32;
                    totalSum += frequency.wrapping_mul(i64::from(i)) as f64;
                    totalSqSum += i64::from(i.wrapping_mul(i)).wrapping_mul(frequency) as f64;
                }
            }
            totalCount = totalCount.wrapping_add(leftCdf);
        }
        if let Some(hist) = hist { return empirical(path, hist, modeCount); }
        self.fromMoments(path, totalSum, totalSqSum, totalCount)
    }

    fn fromMoments(self, path: &str, sum: f64, sqSum: f64, count: i64) -> HtsResult<IntegerDistribution> {
        if count == 0 { return Err(missing(path)); }
        let mean = sum / count as f64;
        let variance = (sqSum / count as f64 - mean * mean).abs();
        self.fromMeanAndStdDeviation(mean, math::sqrt(variance))
    }

    fn fromSerializationFile(self, path: &str) -> HtsResult<IntegerDistribution> {
        let libraries = ReadMetadata::readStandaloneCDFs(path)?;
        if self == Self::NORMAL {
            // Only the NORMAL enum overrides the binary loader. It returns
            // an empirical density reconstructed from the single-precision CDF.
            let mut hist = IntHistogram::new(2000);
            let mut modeCount = 0;
            for lib in libraries {
                let cdf = lib.cdfFractions;
                let Some(&first) = cdf.first() else { return Err(missing(path)) };
                hist.addFrequency(0, math::round_f64(f64::from(first * lib.nCounts as f32)).clamp(i64::from(i32::MIN), i64::from(i32::MAX)))?;
                for i in 1..cdf.len() - 1 {
                    let fraction = f64::from(cdf[i] - cdf[i - 1]);
                    let count = math::round_f64(fraction * lib.nCounts as f64);
                    modeCount = modeCount.max(count);
                    hist.addFrequency(i, count)?;
                }
            }
            return empirical(path, hist, modeCount);
        }
        let (mut totalSum, mut totalSqSum, mut totalCount) = (0., 0., 0i64);
        for lib in libraries {
            for (index, pair) in lib.cdfFractions.windows(2).enumerate() {
                let i = (index + 1) as f64;
                let fraction = f64::from(pair[1] - pair[0]);
                let count = fraction * lib.nCounts as f64;
                totalSum += count * i;
                totalSqSum += count * i * i;
            }
            totalCount = totalCount.wrapping_add(lib.nCounts);
        }
        self.fromMoments(path, totalSum, totalSqSum, totalCount)
    }
}
