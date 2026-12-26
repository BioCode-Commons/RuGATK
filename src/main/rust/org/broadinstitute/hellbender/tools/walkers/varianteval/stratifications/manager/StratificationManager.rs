//! Product of the stratification states. Unobserved combinations still have rows.
use super::{
    context::EvaluationContext,
    strat::Locus,
    strat_node::{Level, StratNode},
    stratifier::Stratifier as _,
    *,
};
use crate::simple_interval::SimpleInterval;

pub(super) struct StratificationManager {
    levels: Vec<Level>,
    pub contexts: Vec<EvaluationContext>,
}

impl StratificationManager {
    pub fn new(
        options: &VariantEvalArgumentCollection,
        ranges: &[SimpleInterval],
    ) -> HtsResult<Self> {
        let levels = Self::buildStratificationTree(options, ranges)?;
        let contexts = Self::assignKeys(StratNode::new(&levels));
        Ok(Self { levels, contexts })
    }

    fn buildStratificationTree(
        options: &VariantEvalArgumentCollection,
        ranges: &[SimpleInterval],
    ) -> HtsResult<Vec<Level>> {
        let mut levels = Vec::with_capacity(options.strata.len());
        let mut stride = 1;
        for &strat in options.strata.iter().rev() {
            let names = strat.getAllStates(options, ranges);
            let level = Level::new(strat, names, stride)?;
            stride = StratNode::new(std::slice::from_ref(&level)).size();
            levels.push(level);
        }
        levels.reverse();
        Ok(levels)
    }

    fn assignKeys(root: StratNode) -> Vec<EvaluationContext> {
        let mut contexts = Vec::with_capacity(root.size());
        for node in root.iterator() {
            if let Some(key) = node.getKey() {
                debug_assert_eq!(key, contexts.len());
                contexts.push(EvaluationContext::default());
            }
        }
        contexts
    }

    pub fn getKeys(
        &self,
        locus: &Locus,
        expressions: &jexl_expression::JexlExpression,
        keys: &mut Vec<usize>,
    ) -> HtsResult<()> {
        StratNode::new(&self.levels).find(locus, expressions, keys)
    }

    pub fn getStratsAndStatesForKey(&self, key: usize) -> impl Iterator<Item = String> + '_ {
        self.levels.iter().map(move |d| d.state(key).to_owned())
    }

    pub fn getStratsAndStatesStringForKey(&self, key: usize) -> String {
        let mut value = String::new();
        for dim in &self.levels {
            value.push_str(dim.stratifier.name());
            value.push(':');
            value.push_str(dim.state(key));
        }
        value
    }
}
