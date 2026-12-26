use super::{sortable_jexl::SortableJexlVCMatchExp, HtsResult, VC};
use crate::variant_filtration::{expressionError, initializeSiteExpressions};
use ruhtsjdk::htsjdk::variant::variantcontext::{JexlMissingValueTreatment, VariantContextUtils};

const NONE: &str = "none";

pub(super) struct JexlExpression {
    expressions: Vec<SortableJexlVCMatchExp>,
}

impl JexlExpression {
    pub(super) fn new(names: &[String], expressions: &[String]) -> HtsResult<Self> {
        let mut expressions: Vec<_> = initializeSiteExpressions(names, expressions)?
            .into_iter()
            .map(SortableJexlVCMatchExp)
            .collect();
        expressions.sort_unstable_by(SortableJexlVCMatchExp::compareTo);
        Ok(Self { expressions })
    }

    pub(super) fn states(&self) -> Vec<String> {
        std::iter::once(NONE)
            .chain(
                self.expressions
                    .iter()
                    .map(|e| e.0.name())
                    .filter(|&name| name != NONE),
            )
            .map(str::to_owned)
            .collect()
    }

    /// Expression ordinals and the HashMap iteration order can differ.
    pub(super) fn getRelevantStates(
        &self,
        eval: Option<&VC>,
        offsets: &[usize],
        keys: &mut Vec<usize>,
    ) -> HtsResult<()> {
        let first = offsets[0];
        if eval.is_none() || self.expressions.is_empty() {
            if first != 0 {
                for k in keys {
                    *k += first;
                }
            }
            return Ok(());
        }
        let vc = eval.unwrap();
        let n = keys.len();
        let mut positions = offsets[1..].iter();
        for expression in &self.expressions {
            let matches = VariantContextUtils::matchRecord(
                vc,
                None,
                &expression.0,
                JexlMissingValueTreatment::TREAT_AS_MISMATCH,
            )
            .map_err(expressionError)?;
            // A selector named "none" reuses the unconditional key in
            // Java's LinkedHashMap of states and its Set of result keys.
            if expression.0.name() == NONE {
                continue;
            }
            let offset = *positions
                .next()
                .ok_or("Missing JEXL stratification state")?;
            if matches {
                for i in 0..n {
                    keys.push(keys[i] + offset);
                }
            }
        }
        if first != 0 {
            for key in &mut keys[..n] {
                *key += first;
            }
        }
        Ok(())
    }
}
