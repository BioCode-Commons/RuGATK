//! Per-sample Dirichlet pseudo-counts with and without read evidence.
use super::{
    genotype_annotation::{normalizeSumToOne, GenotypeAnnotation},
    variant_annotation::VariantAnnotation,
    internal, Failure, HtsResult, Line, ParsedArguments, VC,
};
use crate::gatk_vcf_constants::{PSEUDO_DEPTH_KEY, PSEUDO_FRACTION_KEY};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, GenotypeBuilder},
    vcf::{VCFFormatHeaderLine, VCFHeaderLineCount, VCFHeaderLineType},
};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::collections::HashMap;

const PRIOR: &str = "dirichlet-prior-pseudo-count";
const KEEP: &str = "dirichlet-keep-prior-in-count";
const DECAY: &str = "pseudo-count-weight-decay-rate";

struct Counts {
    prior: Vec<f64>,
    stable: Option<(String, String)>,
}

pub struct AllelePseudoDepth {
    pub prior: f64,
    pub keepPriorInCount: bool,
    pub weightDecay: f64,
    priorPseudoCounts: HashMap<usize, Counts>,
}

impl VariantAnnotation for AllelePseudoDepth {
    fn getKeyNames(&self) -> &'static [&'static str] { &[PSEUDO_DEPTH_KEY, PSEUDO_FRACTION_KEY] }

    fn getDescriptions(&self) -> HtsResult<Vec<Line>> {
        Self::headerLines()
    }
}

impl AllelePseudoDepth {
    pub(super) fn headerLines() -> HtsResult<Vec<Line>> {
        let line = |key, description| VCFFormatHeaderLine::new(
            key, VCFHeaderLineCount::R, VCFHeaderLineType::Float, description
        ).map(Line::from).map_err(internal);
        Ok(vec![
            line(PSEUDO_DEPTH_KEY, "Allele depth based on Dirichlet posterior pseudo-counts")?,
            line(PSEUDO_FRACTION_KEY, "Allele Fraction based on Dirichlet posterior pseudo-counts")?,
        ])
    }
}

impl AllelePseudoDepth {
    pub(super) fn new(args: &ParsedArguments, enabled: bool) -> HtsResult<Option<Self>> {
        let number = |name: &str| -> HtsResult<f64> {
            let Some(raw) = args.get(name) else { return Ok(1.); };
            if raw == "null" {
                return Err(Failure(1, format!(
                    "Illegal argument value: Argument '{name}' is not a nullable argument type."
                )));
            }
            double::parseDouble(&JStr::from(raw)).map_err(|_| Failure(1, format!(
                "Argument {name} has a bad value: {raw}. Failure constructing 'Double' from the string '{raw}'."
            )))
        };
        let prior = number(PRIOR)?;
        let decay = number(DECAY)?;
        if decay < 0. {
            return Err(Failure(1, format!(
                "Argument {DECAY} has a bad value: {}. minimum allowed value 0.0",
                double::toString(decay)
            )));
        }
        for key in [PRIOR, KEEP, DECAY] {
            if !enabled && args.has(key) {
                return Err(Failure(1, format!("Argument \"/{key}\" is only valid when the argument \"AllelePseudoDepth\" is specified")));
            }
        }
        Ok(enabled.then(|| Self {
            prior, weightDecay: decay, keepPriorInCount: args.get(KEEP) == Some("true"), priorPseudoCounts: HashMap::new(),
        }))
    }

    fn composePriorPseudoCounts(&mut self, n: usize) -> &mut Counts {
        self.priorPseudoCounts.entry(n).or_insert_with(|| Counts { prior: vec![self.prior; n], stable: None })
    }
}

// DecimalFormat("#.##") and "#.####": half-even on the represented
// binary value, with no trailing zeroes or trailing decimal point.
fn formatRepeated(value: f64, decimals: usize, n: usize) -> String {
    let fixed = if value == f64::INFINITY {
        "∞".to_owned()
    } else if value >= 9_007_199_254_740_992. {
        // DecimalFormat expands the JDK decimal digits for large exponents
        // instead of printing the exact (potentially 309-digit) integer.
        let text = double::toString(value);
        if let Some((mantissa, exponent)) = text.split_once('E') {
            let mut digits = mantissa.replace('.', "");
            let width = exponent.parse::<usize>().expect("positive JDK decimal exponent") + 1;
            digits.extend(std::iter::repeat_n('0', width.saturating_sub(digits.len())));
            digits.push_str(".0");
            digits
        } else { text }
    } else {
        format!("{value:.decimals$}")
    };
    let value = fixed.trim_end_matches('0').trim_end_matches('.');
    let mut result = String::with_capacity(n * (value.len() + 1));
    for i in 0..n {
        if i > 0 { result.push(','); }
        result.push_str(value);
    }
    result
}

impl GenotypeAnnotation for AllelePseudoDepth {
    fn annotate(&mut self, vc: &VC, _: &Genotype, gb: &mut GenotypeBuilder) -> HtsResult<()> {
        let n = vc.getAlleles().len();
        if n <= 1 { return Ok(()); }
        let keep = self.keepPriorInCount;
        // With no reads GATK aliases 'posteriors' to its cached prior.
        // Normalization returns a fresh array. The subsequent subtraction
        // updates the cache for the next genotype with this allele count.
        let counts = self.composePriorPseudoCounts(n);
        if let Some((depth, fraction)) = &counts.stable {
            gb.attribute(PSEUDO_DEPTH_KEY, depth.clone()).map_err(internal)?;
            gb.attribute(PSEUDO_FRACTION_KEY, fraction.clone()).map_err(internal)?;
            return Ok(());
        }
        let prior = &mut counts.prior;
        let unchanged = keep || prior[0] == 0.;
        let mut frequencies = prior.clone();
        normalizeSumToOne(&mut frequencies)?;
        if !keep {
            for count in prior.iter_mut() { *count -= *count; }
        }
        let depth = formatRepeated(prior[0], 2, n);
        let fraction = formatRepeated(frequencies[0], 4, n);
        // In a no-read traversal, counts never change after reaching zero
        // or when the caller opts to keep the prior.
        if unchanged { counts.stable = Some((depth.clone(), fraction.clone())); }
        gb.attribute(PSEUDO_DEPTH_KEY, depth).map_err(internal)?;
        gb.attribute(PSEUDO_FRACTION_KEY, fraction).map_err(internal)?;
        Ok(())
    }
}

#[cfg(not(feature = "htsjdk-jni"))]
pub use evidence::{SampleLikelihoods, Scale};
#[cfg(not(feature = "htsjdk-jni"))]
mod evidence {
    use super::AllelePseudoDepth;
    use crate::{
        copy_number_argument_validation_utils::illegalArgument,
        failure::{Failure, HtsResult},
        gatk_vcf_constants as keys,
        likelihood_matrix::LikelihoodMatrix,
        queryname_sam::exception,
        somatic_likelihoods_engine::alleleFractionsPosterior,
        subsetted_likelihood_matrix::SubsettedLikelihoodMatrix,
        variant_walker_base_native::internal,
    };
    use ruhtsjdk::htsjdk::variant::variantcontext::{Allele, GenotypeBuilder};
    use rupicard_core::picard::fingerprint::haplotype_probabilities_using_log_likelihoods::probability_pow10;
    use std::{collections::HashMap, fmt::Write};

    /// Log10 input requires the read mapping qualities in evidence order.
    #[derive(Clone, Copy)]
    pub enum Scale<'a> {
        NaturalLog,
        Log10(&'a [i32]),
    }
    pub struct SampleLikelihoods<'a> {
        pub alleles: &'a [Allele],
        pub matrix: LikelihoodMatrix<'a>,
        pub scale: Scale<'a>,
    }
    impl Default for AllelePseudoDepth {
        fn default() -> Self {
            Self {
                prior: 1.,
                keepPriorInCount: false,
                weightDecay: 1.,
                priorPseudoCounts: HashMap::new(),
            }
        }
    }
    impl AllelePseudoDepth {
        pub fn annotateWithLikelihoods(
            &mut self,
            allelesToEmit: &[Allele],
            gb: &mut GenotypeBuilder,
            likelihoods: Option<SampleLikelihoods<'_>>,
        ) -> HtsResult<()> {
            let Some(sample) = likelihoods else {
                return Ok(());
            };
            if allelesToEmit.len() <= 1 {
                return Ok(());
            }
            let (counts, frequencies) = self.calculate(allelesToEmit, sample)?;
            gb.attribute(keys::PSEUDO_DEPTH_KEY, formatValues::<2>(&counts))
                .map_err(internal)?;
            gb.attribute(keys::PSEUDO_FRACTION_KEY, formatValues::<4>(&frequencies))
                .map_err(internal)?;
            Ok(())
        }

        pub fn calculate(
            &mut self,
            allelesToEmit: &[Allele],
            sample: SampleLikelihoods<'_>,
        ) -> HtsResult<(Vec<f64>, Vec<f64>)> {
            let keep = self.keepPriorInCount;
            let decay = self.weightDecay;
            let prior = &mut self.composePriorPseudoCounts(allelesToEmit.len()).prior;
            let matrix = sample.matrix;
            let count = matrix.evidenceCount();
            let evidence;
            let projected;
            // Row projection needs only the number of reads. Zero-sized evidence
            // identities avoid allocating or decoding the reads during that step.
            let selected = if allelesToEmit.len() == matrix.numberOfAlleles() as usize {
                matrix
            } else {
                evidence = vec![(); count as usize];
                let sub = SubsettedLikelihoodMatrix::new(
                    matrix,
                    sample.alleles,
                    &evidence,
                    allelesToEmit.to_vec(),
                )?;
                projected = sub.borrowedRows();
                LikelihoodMatrix::new(&projected, count).map_err(illegalArgument)?
            };
            let mut posteriors = if count == 0 {
                prior.to_vec()
            } else {
                let transformed;
                let rows;
                let lkMatrix = match sample.scale {
                    Scale::NaturalLog => selected,
                    Scale::Log10(mapq) => {
                        transformed = Self::composeInputLikelihoodMatrix(selected, mapq)?;
                        rows = transformed.iter().map(Vec::as_slice).collect::<Vec<_>>();
                        LikelihoodMatrix::new(&rows, count).map_err(illegalArgument)?
                    }
                };
                let weights = Self::calculateWeights(lkMatrix, decay)?;
                alleleFractionsPosterior(lkMatrix, prior, weights.as_deref())?
            };
            let mut frequencies = posteriors.clone();
            super::normalizeSumToOne(&mut frequencies)?;
            if !keep {
                for (x, &p) in posteriors.iter_mut().zip(prior.iter()) {
                    *x -= p;
                }
                if count == 0 {
                    // The Java empty-sample path aliases posteriors to the cached prior.
                    // Its subtraction therefore affects later samples of this size.
                    prior.copy_from_slice(&posteriors);
                }
            }
            Ok((posteriors, frequencies))
        }
        fn composeInputLikelihoodMatrix(
            matrix: LikelihoodMatrix<'_>,
            mapq: &[i32],
        ) -> HtsResult<Vec<Vec<f64>>> {
            let mut data = Vec::with_capacity(matrix.rows().len());
            for (row, values) in matrix.rows().iter().enumerate() {
                // In the upstream visitor the quality lookup is by allele row.
                let mq = mapq.get(row).ok_or_else(|| {
                    exception(
                        "java.lang.IndexOutOfBoundsException",
                        format!("Index {row} out of bounds for length {}", mapq.len()),
                    )
                })?;
                let floor = -0.1 * f64::from(*mq);
                data.push(
                    values
                        .iter()
                        .map(|&x| {
                            let v = if x.is_nan()
                                || x > floor
                                || x == 0. && floor == 0. && x.is_sign_positive()
                            {
                                x
                            } else {
                                floor
                            };
                            v * std::f64::consts::LN_10
                        })
                        .collect(),
                );
            }
            Ok(data)
        }

        pub fn calculateWeights(
            lkMatrix: LikelihoodMatrix<'_>,
            weightDecay: f64,
        ) -> HtsResult<Option<Vec<f64>>> {
            if weightDecay == 0. {
                return Ok(None);
            }
            if weightDecay < 0. {
                return Err(illegalArgument("the weight decay must be 0 or greater"));
            }
            let Some((first, others)) = lkMatrix.rows().split_first() else {
                return Err(exception(
                    "org.apache.commons.math3.exception.OutOfRangeException",
                    "row index (0)",
                ));
            };
            let mut result = Vec::with_capacity(first.len());
            for (i, &start) in first.iter().enumerate() {
                let mut best = start;
                let mut secondBest = f64::NEG_INFINITY;
                for row in others {
                    let val = row[i];
                    if val > best {
                        secondBest = best;
                        best = val;
                    } else if val > secondBest {
                        secondBest = val;
                    }
                }
                let x = 1. - probability_pow10(secondBest - best);
                let y = if weightDecay == 1. {
                    x
                } else if weightDecay == 2. {
                    x * x
                } else if weightDecay == 0.5 {
                    x.sqrt()
                } else {
                    return Err(Failure(69,"AllelePseudoDepth requires JDK Math.pow for this --pseudo-count-weight-decay-rate".to_owned()));
                };
                result.push(y);
            }
            Ok(Some(result))
        }
    }
    /// DecimalFormat("#.##") / DecimalFormat("#.####") use half-even rounding
    /// and optional trailing zeroes. Preserve a negative sign on rounded zero.
    fn formatValues<const N: usize>(values: &[f64]) -> String {
        let mut result = String::new();
        for (i, &x) in values.iter().enumerate() {
            if i != 0 {
                result.push(',');
            }
            if x >= 9_007_199_254_740_992. {
                result.push_str(&super::formatRepeated(x, N, 1));
            } else if x.is_infinite() {
                if x.is_sign_negative() {
                    result.push('-');
                }
                result.push('∞');
            } else if x.is_nan() {
                result.push_str("NaN");
            } else {
                let _ = write!(result, "{x:.N$}");
                while result.ends_with('0') {
                    result.pop();
                }
                if result.ends_with('.') {
                    result.pop();
                }
            }
        }
        result
    }
}
