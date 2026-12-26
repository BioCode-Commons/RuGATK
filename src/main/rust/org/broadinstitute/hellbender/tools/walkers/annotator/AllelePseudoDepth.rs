//! AllelePseudoDepth for the empty-evidence branch of VariantAnnotator.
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

pub(super) struct AllelePseudoDepth {
    prior: f64,
    keepPriorInCount: bool,
    priorPseudoCounts: HashMap<usize, Counts>,
}

impl VariantAnnotation for AllelePseudoDepth {
    fn getKeyNames(&self) -> &'static [&'static str] { &[PSEUDO_DEPTH_KEY, PSEUDO_FRACTION_KEY] }

    fn getDescriptions(&self) -> HtsResult<Vec<Line>> {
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
            prior, keepPriorInCount: args.get(KEEP) == Some("true"), priorPseudoCounts: HashMap::new(),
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
