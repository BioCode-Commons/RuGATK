//! A node is a view of a complete subtree. Siblings have identical domains
//! below them, so they share the same levels and differ only in their first key.
use super::{
    jexl_expression::JexlExpression,
    strat::{Locus, Stratifier},
    strat_node_iterator::StratNodeIterator,
    user, Failure, HtsResult,
};
use rupicard_jdk::java::{
    lang::j_str::JStr,
    util::hash_map::{HashMap as JavaMap, StringValueMap},
};
use std::collections::HashMap;

pub(super) struct Level {
    pub(super) stratifier: Stratifier,
    // GetRelevantStates uses the stratifier's original enumeration, whereas
    // StratNode walks the HashMap copy of its LinkedHashMap of children.
    names: Vec<String>,
    order: Vec<usize>,
    offsets: Vec<usize>,
    indices: HashMap<String, usize>,
    stride: usize,
}

impl Level {
    pub(super) fn new(
        stratifier: Stratifier,
        mut names: Vec<String>,
        stride: usize,
    ) -> HtsResult<Self> {
        // Repeated keys replace the value in the original LinkedHashMap.
        let mut indices = HashMap::with_capacity(names.len());
        names.retain(|name| {
            let next = indices.len();
            if let std::collections::hash_map::Entry::Vacant(slot) = indices.entry(name.clone()) {
                slot.insert(next);
                true
            } else {
                false
            }
        });
        if names.is_empty() {
            return Err(Failure(3, format!("State {} is empty!", stratifier.name())));
        }
        let n = names.len();
        if !matches!(stride.checked_mul(n), Some(1..=1_000_000)) {
            return Err(Failure(
                69,
                "VariantEval stratification exceeds one million groups.".into(),
            ));
        }
        // HashMap(Map) sizes the table from the number of distinct states.
        let capacity = (n as f32 / 0.75 + 1.0) as i32;
        let mut order = Vec::with_capacity(n);
        if matches!(stratifier, Stratifier::AlleleCount | Stratifier::IndelSize) {
            let mut children = JavaMap::<i32, usize>::withCapacity(capacity)
                .map_err(|_| user("Invalid stratification state count"))?;
            for (index, name) in names.iter().enumerate() {
                children
                    .put(name.parse().map_err(user)?, index)
                    .map_err(user)?;
            }
            order.extend(children.values().map_err(user)?.copied());
        } else if n <= 8 {
            // A bucket cannot treeify before its ninth insertion.
            let mut children = JavaMap::<&str, usize>::withCapacity(capacity)
                .map_err(|_| user("Invalid stratification state count"))?;
            for (index, name) in names.iter().enumerate() {
                children.put(name.as_str(), index).map_err(user)?;
            }
            order.extend(children.values().map_err(user)?.copied());
        } else {
            let children = StringValueMap::fromStringEntries(
                names
                    .iter()
                    .enumerate()
                    .map(|(i, name)| (JStr::from(name), i)),
            );
            order.extend(children.values().copied());
        }
        let mut offsets = vec![0; n];
        for (rank, &i) in order.iter().enumerate() {
            offsets[i] = rank * stride;
        }
        for index in indices.values_mut() {
            *index = offsets[*index];
        }
        Ok(Self {
            stratifier,
            names,
            order,
            offsets,
            indices,
            stride,
        })
    }

    pub(super) fn state(&self, key: usize) -> &str {
        &self.names[self.order[(key / self.stride) % self.order.len()]]
    }
}

#[derive(Clone, Copy)]
pub(super) struct StratNode<'a> {
    levels: &'a [Level],
    first: usize,
}

impl<'a> StratNode<'a> {
    pub(super) fn new(levels: &'a [Level]) -> Self {
        Self { levels, first: 0 }
    }

    pub(super) fn size(self) -> usize {
        self.levels.first().map_or(1, |d| d.names.len() * d.stride)
    }

    pub(super) fn isLeaf(self) -> bool {
        self.levels.is_empty()
    }

    pub(super) fn getKey(self) -> Option<usize> {
        self.isLeaf().then_some(self.first)
    }

    pub(super) fn getSubnodes(self) -> impl ExactSizeIterator<Item = Self> {
        let (count, stride) = self
            .levels
            .first()
            .map_or((0, 0), |d| (d.names.len(), d.stride));
        (0..count).map(move |i| Self {
            levels: &self.levels[1..],
            first: self.first + i * stride,
        })
    }

    pub(super) fn iterator(self) -> StratNodeIterator<'a> {
        StratNodeIterator::new(self, self.levels.len())
    }

    // All active prefixes have the same suffix tree. Expand them in one
    // reusable vector and evaluate each expression only once per locus.
    pub(super) fn find(
        self,
        locus: &Locus,
        expressions: &JexlExpression,
        keys: &mut Vec<usize>,
    ) -> HtsResult<()> {
        keys.clear();
        keys.push(self.first);
        for level in self.levels {
            if level.stratifier == Stratifier::JexlExpression {
                expressions.getRelevantStates(locus.eval, &level.offsets, keys)?;
                continue;
            }
            let mut states = level.stratifier.getRelevantStates(locus, &level.names)?;
            let Some(first) = states.next() else {
                keys.clear();
                break;
            };
            let offset = |s: &str| {
                level
                    .indices
                    .get(s)
                    .copied()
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
}
