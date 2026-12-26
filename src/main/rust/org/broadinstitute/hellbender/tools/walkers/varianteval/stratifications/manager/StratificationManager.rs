//! Product of the stratification states. Unobserved combinations still have rows.
use super::{
    context::EvaluationContext,
    stratifier::Stratifier as _,
    strat::{Locus, Stratifier},
    *,
};
use crate::simple_interval::SimpleInterval;
use std::collections::HashMap;
struct Dimension {
    strat: Stratifier,
    names: Vec<String>,
    indices: HashMap<String, usize>,
    stride: usize,
}
pub(super) struct StratificationManager {
    dimensions: Vec<Dimension>,
    pub contexts: Vec<EvaluationContext>,
}
impl StratificationManager {
    pub fn new(
        options: &VariantEvalArgumentCollection,
        ranges: &[SimpleInterval],
    ) -> HtsResult<Self> {
        let mut dimensions = Vec::new();
        let mut n = 1;
        for &strat in options.strata.iter().rev() {
            let mut names = strat.getAllStates(options, ranges);
            if matches!(
                strat,
                Stratifier::CompFeatureInput | Stratifier::EvalFeatureInput
            ) {
                let mut unique = std::collections::HashSet::new();
                names.retain(|name| unique.insert(name.clone()));
            }
            let indices: HashMap<_, _> = names
                .iter()
                .enumerate()
                .map(|(i, s)| (s.clone(), i))
                .collect();
            if indices.len() != names.len() {
                return Err(Failure(
                    69,
                    format!("VariantEval requires distinct labels for {}", strat.name()),
                ));
            }
            let stride = n;
            n = names
                .len()
                .checked_mul(stride)
                .filter(|&x| x <= 1_000_000)
                .ok_or_else(|| {
                    Failure(
                        69,
                        "VariantEval stratification exceeds one million groups.".into(),
                    )
                })?;
            dimensions.push(Dimension {
                strat,
                names,
                indices,
                stride,
            });
        }
        dimensions.reverse();
        let contexts = (0..n).map(|_| EvaluationContext::default()).collect();
        Ok(Self {
            dimensions,
            contexts,
        })
    }
    pub fn getKeys(
        &self, locus: &Locus, expressions: &jexl_expression::JexlExpression,
        keys: &mut Vec<usize>,
    ) -> HtsResult<()> {
        keys.clear();
        keys.push(0);
        for dim in &self.dimensions {
            if dim.strat == Stratifier::JexlExpression {
                expressions.getRelevantStates(locus.eval, dim.stride, keys)?;
                continue;
            }
            let mut states = dim.strat.getRelevantStates(locus, &dim.names)?;
            let Some(first) = states.next() else {
                keys.clear();
                break;
            };
            let offset = |s: &str| {
                dim.indices
                    .get(s)
                    .map(|i| i * dim.stride)
                    .ok_or("Missing stratification state")
            };
            let a = offset(first)?;
            let n = keys.len();
            for second in states {
                let b = offset(second)?;
                for i in 0..n {
                    keys.push(keys[i] + b);
                }
            }
            for k in &mut keys[..n] {
                *k += a;
            }
        }
        Ok(())
    }
    pub fn getStratsAndStatesForKey(&self, key: usize) -> Vec<String> {
        self.dimensions
            .iter()
            .map(|d| d.names[(key / d.stride) % d.names.len()].clone())
            .collect()
    }
    pub fn getStratsAndStatesStringForKey(&self, key: usize) -> String {
        let mut value = String::new();
        for dim in &self.dimensions {
            value.push_str(dim.strat.name());
            value.push(':');
            value.push_str(&dim.names[(key / dim.stride) % dim.names.len()]);
        }
        value
    }
}
